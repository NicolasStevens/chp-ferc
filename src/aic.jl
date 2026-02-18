#=
dispatch_problem:
- Julia version: 1.5.3
- Author: Nicolas
- Date: 2024-07-18
=#

function aicProblem(generators, periods, generators_data, demand, dispatch_prod, dispatch_commit, 
        dispatch_startup, dispatch_shutdown, dispatch_delta)
    # Extract relevant data
    startup_categories = Dict(g => 1:length(gen["startup"]) for (g,gen) in generators_data)
    pwl_points = Dict(g => 1:length(gen["piecewise_production"]) for (g,gen) in generators_data)
    aic_problem = Model(() -> Gurobi.Optimizer(GUROBI_ENV))

    AIC_epsilon = 0.001 # was 0.001
    AIC_epsilon2 = 0.000  # was 0.0001. Only needed to solve instance  2015-09-01_lw
    # Generators variables
    @variable(aic_problem, 0 <= commit[g in generators, t in periods] <= dispatch_commit[g,t] + AIC_epsilon2)
    @variable(aic_problem, 0 <= startup[g in generators, t in periods] <= dispatch_startup[g,t] +AIC_epsilon2)
    @variable(aic_problem, 0 <= shutdown[g in generators, t in periods] <= 1.0)#dispatch_shutdown[g,t])
    @variable(aic_problem, 0 <= prod[g in generators, t in periods] <= dispatch_prod[g,t] + AIC_epsilon)
    @variable(aic_problem, 0 <= delta[g in generators, s in startup_categories[g], t in periods] <= dispatch_delta[g,s,t])
    @variable(aic_problem, cost[generators, periods])
    @variable(aic_problem, 0 <= pwl_prod[g in generators, pwl_points[g], periods] <= 1)
    @variable(aic_problem, total_cost[generators])

    # Objective - minimize production cost
    @objective(aic_problem, Min,
        sum(total_cost[g] for g in generators)  # for sake of clarity, we define the total cost of each gen separatly
    )

    @constraint(aic_problem, [g in generators],
        total_cost[g] >= sum(cost[g, t] + generators_data[g]["piecewise_production"][1]["cost"] * commit[g, t]
        + sum(delta[g, s, t] * generators_data[g]["startup"][s]["cost"] for s in startup_categories[g])
        for t in periods)
    )

    # Market-clearing constraint
    @constraint(aic_problem, MC_cons[t in periods],
        sum(generators_data[g]["power_output_minimum"] * commit[g, t] + prod[g, t] for g in generators) == demand[t]
    )

    # Generator constraints
    @constraint(aic_problem, Pmax_aic[g in generators, t in periods],
        prod[g, t] <= commit[g, t] * (dispatch_prod[g,t] + AIC_epsilon)
    )

    @constraint(aic_problem, shutdownRelaxation[g in generators, t in periods; t>1], # this constraint relax the shutown variable to the optimal, except for the period 1, to maintain possibility of inaction.
        shutdown[g, t] <= dispatch_shutdown[g,t]
    )

    @constraint(aic_problem, Pmax_cons1[g in generators, t in periods],  # Pmax when startup
        prod[g, t] <= (generators_data[g]["power_output_maximum"]
        - generators_data[g]["power_output_minimum"] + AIC_epsilon) * commit[g, t]
        - max(generators_data[g]["power_output_maximum"]
        - generators_data[g]["ramp_startup_limit"], 0.0) * startup[g, t] 
    )

    @constraint(aic_problem, Pmax_cons2[g in generators, t in periods, t2 in periods; t2-t==1],  # Pmax when shutdown
    prod[g, t] <= (generators_data[g]["power_output_maximum"]
    - generators_data[g]["power_output_minimum"] ) * commit[g, t]
    - max(generators_data[g]["power_output_maximum"]
    - generators_data[g]["ramp_shutdown_limit"], 0.0) * shutdown[g, t2]
    )

    @constraint(aic_problem, [g in generators, t1 in periods, t2 in periods; t2-t1==1],
        startup[g, t2] - shutdown[g, t2] == commit[g, t2] - commit[g, t1]
    )

    @constraint(aic_problem, [g in generators, t in periods; t==1],
        startup[g, t] - shutdown[g, t] == commit[g, t] - generators_data[g]["unit_on_t0"]
    )

    @constraint(aic_problem, [g in generators, t in periods; t==1],
    generators_data[g]["unit_on_t0"] *
    (generators_data[g]["power_output_t0"] - generators_data[g]["power_output_minimum"])
    <= generators_data[g]["unit_on_t0"] *
    (generators_data[g]["power_output_maximum"] - generators_data[g]["power_output_minimum"])
    - max(generators_data[g]["power_output_maximum"] - generators_data[g]["ramp_shutdown_limit"], 0) * shutdown[g, t]
    )

    # min up and down time
    @constraint(aic_problem, min_up_time[g in generators, t in periods; t>=min(generators_data[g]["time_up_minimum"], maximum(periods))],
        sum(startup[g, t2] for t2 in periods
        if (t2 >= t - min(generators_data[g]["time_up_minimum"], maximum(periods))+1 && t2<=t))
            <= commit[g, t]
    )

    @constraint(aic_problem, min_down_time[g in generators, t in periods; t>=min(generators_data[g]["time_down_minimum"], maximum(periods))],
        sum(shutdown[g, t2] for t2 in periods
        if (t2 >= t - min(generators_data[g]["time_down_minimum"], maximum(periods))+1 && t2<=t))
            <= 1 - commit[g, t]
    )

    for g in generators
        if generators_data[g]["unit_on_t0"] == 1  # min up time if generator is on in t=0
            @constraint(aic_problem,
                sum(commit[g, t] - 1 for t in periods if (t <= min(generators_data[g]["time_up_minimum"]-generators_data[g]["time_up_t0"], maximum(periods)))) == 0
            )
        else  # min down time if generator is off in t=0
            @constraint(aic_problem,
                sum(commit[g, t] for t in periods if (t <= min(generators_data[g]["time_down_minimum"]-generators_data[g]["time_down_t0"], maximum(periods)))) == 0
            )
        end
    end

    # ramp constraints
    @constraint(aic_problem, rampup[g in generators, t1 in periods, t2 in periods; t2-t1==1],
        prod[g, t2] - prod[g, t1] <= generators_data[g]["ramp_up_limit"]
    )

    @constraint(aic_problem, rampupinit[g in generators, t in periods; t==1],
        prod[g, t] - generators_data[g]["unit_on_t0"] *
        (generators_data[g]["power_output_t0"] - generators_data[g]["power_output_minimum"])
        <= generators_data[g]["ramp_up_limit"] # initial condition
    )

    @constraint(aic_problem, rampdown[g in generators, t1 in periods, t2 in periods; t2-t1==1],
        - prod[g, t2] + prod[g, t1] <= generators_data[g]["ramp_down_limit"]
    )

    @constraint(aic_problem, rampdowninit[g in generators, t in periods; t==1],
        - prod[g, t] + generators_data[g]["unit_on_t0"] *
        (generators_data[g]["power_output_t0"] - generators_data[g]["power_output_minimum"])
        <= generators_data[g]["ramp_down_limit"] # initial condition
    )

    # must-run constraint
    @constraint(aic_problem, must_run[g in generators, t in periods],
        commit[g, t] >= generators_data[g]["must_run"]
    )

    # cost structure
    @constraint(aic_problem, [g in generators, t in periods],
    startup[g, t] == sum(delta[g, s, t] for s in startup_categories[g])  # the startup must be of one category
    )

    @constraint(aic_problem, [g in generators, t in periods, s in startup_categories[g]; s < last(startup_categories[g]) && t >= generators_data[g]["startup"][s+1]["lag"]],
    delta[g, s, t] <= sum(shutdown[g, t2] for t2 in periods if (t2 <= t-generators_data[g]["startup"][s]["lag"]) && (t2 >= t-generators_data[g]["startup"][s+1]["lag"]+1)) # find the right startup category
    ) # note that this constraint does not consraint the last category, which makes sense as if all the other categories are set to 0, then there is no choice to be in the last cat.

    @constraint(aic_problem, [g in generators],  # initial condition on the startup category
    0 == sum(
        sum(delta[g, s, t] for t in periods if t>=max(1, generators_data[g]["startup"][s+1]["lag"] - generators_data[g]["time_down_t0"] + 1)
        && t<=min(generators_data[g]["startup"][s+1]["lag"] - 1, maximum(periods)))
        for s in startup_categories[g] if s < last(startup_categories[g]))
    )

    @constraint(aic_problem, [g in generators, t in periods],
    prod[g, t] == sum(pwl_prod[g, l, t] * (generators_data[g]["piecewise_production"][l]["mw"] - generators_data[g]["piecewise_production"][1]["mw"]) for l in pwl_points[g])
    )

    @constraint(aic_problem, [g in generators, t in periods],
    cost[g, t] == sum(pwl_prod[g, l, t] * (generators_data[g]["piecewise_production"][l]["cost"] - generators_data[g]["piecewise_production"][1]["cost"]) for l in pwl_points[g])
    )

    @constraint(aic_problem, [g in generators, t in periods],
    commit[g, t] == sum(pwl_prod[g, l, t] for l in pwl_points[g])
    )

    return aic_problem
end

function aicPricing2(generators, periods, generators_data, demand, 
        dispatch_prod, dispatch_commit, dispatch_cost, dispatch_startup, dispatch_shutdown, dispatch_delta)
    println("--- Computing AIC prices...")
    model = aicProblem(generators, periods, generators_data, demand, dispatch_prod, dispatch_commit, 
        dispatch_startup, dispatch_shutdown, dispatch_delta)
    println("Solving the convex pricing problem")
    #set_optimizer_attribute(dispatch_problem, "Method", 0)
    start_time_aic = time()
    optimize!(model)
    println(termination_status(model))
    println(primal_status(model))
    println(dual_status(model))
    elapsed_aic = time() - start_time_aic
    println("AIC problem solved in $elapsed_aic seconds.")
    
    println("----- AIC prices are:")
    aic_prices = dual.(model[:MC_cons])
    display(aic_prices)
    println("The OPTIMUM COST of pricing problem is: $(objective_value(model))")
    aic_costs = objective_value(model)
    
    aic_commit = value.(model[:commit])
    commit_dif = sum([abs(aic_commit[g,t] - dispatch_commit[g,t]) for g in generators for t in periods])
    aic_startup = value.(model[:startup])
    startup_dif = sum([abs(aic_startup[g,t] - dispatch_startup[g,t]) for g in generators for t in periods])
    aic_shutdown = value.(model[:shutdown])
    shutdown_dif = sum([abs(aic_shutdown[g,t] - dispatch_shutdown[g,t]) for g in generators for t in periods])
    println("The difference of commitment in AIC model is $commit_dif")
    println("The difference of startup in AIC model is $startup_dif")
    println("The difference of shutdown in AIC model is $shutdown_dif")

    # compute the uplifts needed for IP pricing
    println("Computing the uplifts needed with AIC pricing...")
    uplifts = 0.0
    @showprogress  for g in generators
        #println("-> Generator $g")
        subproblem = createSubProblem(generators_data[g], periods, aic_prices)
        optimize!(subproblem)
        uplifts += computeUplifts(dispatch_prod[g,:], dispatch_commit[g,:], dispatch_cost[g], aic_prices,
            generators_data[g], periods, objective_value(subproblem))
    end
    println("----- AIC uplifts are: $uplifts")
    return Dict("AIC_prices" => aic_prices, "AIC_uplifts" => uplifts, "AIC_cost"=>aic_costs)
end

