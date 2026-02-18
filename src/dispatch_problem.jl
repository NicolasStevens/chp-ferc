#=
dispatch_problem:
- Julia version: 1.5.3
- Author: Nicolas
- Date: 2021-03-11
=#

function dispatchProblem(generators, periods, generators_data, demand)
    # Extract relevant data
    startup_categories = Dict(g => 1:length(gen["startup"]) for (g,gen) in generators_data)
    pwl_points = Dict(g => 1:length(gen["piecewise_production"]) for (g,gen) in generators_data)

    dispatch_problem = Model(() -> Gurobi.Optimizer(GUROBI_ENV))
    set_optimizer_attribute(dispatch_problem, "MIPGap", 1e-5)

    # Generators variables
    @variable(dispatch_problem, commit[generators, periods], Bin)
    @variable(dispatch_problem, startup[generators, periods], Bin)
    @variable(dispatch_problem, shutdown[generators, periods], Bin)
    @variable(dispatch_problem, 0 <= prod[generators, periods])
    @variable(dispatch_problem, delta[g in generators, startup_categories[g], periods], Bin)
    @variable(dispatch_problem, cost[generators, periods])
    @variable(dispatch_problem, 0 <= pwl_prod[g in generators, pwl_points[g], periods] <= 1)
    @variable(dispatch_problem, total_cost[generators])

    # Objective - minimize production cost
    @objective(dispatch_problem, Min,
        sum(total_cost[g] for g in generators)  # for sake of clarity, we define the total cost of each gen separatly
    )

    @constraint(dispatch_problem, [g in generators],
        total_cost[g] >= sum(cost[g, t] + generators_data[g]["piecewise_production"][1]["cost"] * commit[g, t]
        + sum(delta[g, s, t] * generators_data[g]["startup"][s]["cost"] for s in startup_categories[g])
        for t in periods)
    )

    # Market-clearing constraint
    @constraint(dispatch_problem, MC_cons[t in periods],
        sum(generators_data[g]["power_output_minimum"] * commit[g, t] + prod[g, t] for g in generators) == demand[t]
    )

    # Generator constraints
    @constraint(dispatch_problem, Pmax_cons1[g in generators, t in periods],  # Pmax when startup
        prod[g, t] <= (generators_data[g]["power_output_maximum"]
        - generators_data[g]["power_output_minimum"]) * commit[g, t]
        - max(generators_data[g]["power_output_maximum"]
        - generators_data[g]["ramp_startup_limit"], 0.0) * startup[g, t]
    )

    @constraint(dispatch_problem, Pmax_cons2[g in generators, t in periods, t2 in periods; t2-t==1],  # Pmax when shutdown
    prod[g, t] <= (generators_data[g]["power_output_maximum"]
    - generators_data[g]["power_output_minimum"]) * commit[g, t]
    - max(generators_data[g]["power_output_maximum"]
    - generators_data[g]["ramp_shutdown_limit"], 0.0) * shutdown[g, t2]
    )

    @constraint(dispatch_problem, [g in generators, t1 in periods, t2 in periods; t2-t1==1],
        startup[g, t2] - shutdown[g, t2] == commit[g, t2] - commit[g, t1]
    )

    @constraint(dispatch_problem, [g in generators, t in periods; t==1],
    startup[g, t] - shutdown[g, t] == commit[g, t] - generators_data[g]["unit_on_t0"]
    )

    @constraint(dispatch_problem, [g in generators, t in periods; t==1],
    generators_data[g]["unit_on_t0"] *
    (generators_data[g]["power_output_t0"] - generators_data[g]["power_output_minimum"])
    <= generators_data[g]["unit_on_t0"] *
    (generators_data[g]["power_output_maximum"] - generators_data[g]["power_output_minimum"])
    - max(generators_data[g]["power_output_maximum"] - generators_data[g]["ramp_shutdown_limit"], 0) * shutdown[g, t]
    )

    # min up and down time
    @constraint(dispatch_problem, min_up_time[g in generators, t in periods; t>=min(generators_data[g]["time_up_minimum"], maximum(periods))],
        sum(startup[g, t2] for t2 in periods
        if (t2 >= t - min(generators_data[g]["time_up_minimum"], maximum(periods))+1 && t2<=t))
            <= commit[g, t]
    )

    @constraint(dispatch_problem, min_down_time[g in generators, t in periods; t>=min(generators_data[g]["time_down_minimum"], maximum(periods))],
        sum(shutdown[g, t2] for t2 in periods
        if (t2 >= t - min(generators_data[g]["time_down_minimum"], maximum(periods))+1 && t2<=t))
            <= 1 - commit[g, t]
    )

    for g in generators
        if generators_data[g]["unit_on_t0"] == 1  # min up time if generator is on in t=0
            @constraint(dispatch_problem,
                sum(commit[g, t] - 1 for t in periods if (t <= min(generators_data[g]["time_up_minimum"]-generators_data[g]["time_up_t0"], maximum(periods)))) == 0
            )
        else  # min down time if generator is off in t=0
            @constraint(dispatch_problem,
                sum(commit[g, t] for t in periods if (t <= min(generators_data[g]["time_down_minimum"]-generators_data[g]["time_down_t0"], maximum(periods)))) == 0
            )
        end
    end

    # ramp constraints
    @constraint(dispatch_problem, rampup[g in generators, t1 in periods, t2 in periods; t2-t1==1],
        prod[g, t2] - prod[g, t1] <= generators_data[g]["ramp_up_limit"]
    )

    @constraint(dispatch_problem, rampupinit[g in generators, t in periods; t==1],
        prod[g, t] - generators_data[g]["unit_on_t0"] *
        (generators_data[g]["power_output_t0"] - generators_data[g]["power_output_minimum"])
        <= generators_data[g]["ramp_up_limit"] # initial condition
    )

    @constraint(dispatch_problem, rampdown[g in generators, t1 in periods, t2 in periods; t2-t1==1],
        - prod[g, t2] + prod[g, t1] <= generators_data[g]["ramp_down_limit"]
    )

    @constraint(dispatch_problem, rampdowninit[g in generators, t in periods; t==1],
        - prod[g, t] + generators_data[g]["unit_on_t0"] *
        (generators_data[g]["power_output_t0"] - generators_data[g]["power_output_minimum"])
        <= generators_data[g]["ramp_down_limit"] # initial condition
    )

    # must-run constraint
    @constraint(dispatch_problem, must_run[g in generators, t in periods],
        commit[g, t] >= generators_data[g]["must_run"]
    )

    # cost structure
    @constraint(dispatch_problem, [g in generators, t in periods],
    startup[g, t] == sum(delta[g, s, t] for s in startup_categories[g])  # the startup must be of one category
    )

    @constraint(dispatch_problem, [g in generators, t in periods, s in startup_categories[g]; s < last(startup_categories[g]) && t >= generators_data[g]["startup"][s+1]["lag"]],
    delta[g, s, t] <= sum(shutdown[g, t2] for t2 in periods if (t2 <= t-generators_data[g]["startup"][s]["lag"]) && (t2 >= t-generators_data[g]["startup"][s+1]["lag"]+1)) # find the right startup category
    ) # note that this constraint does not consraint the last category, which makes sense as if all the other categories are set to 0, then there is no choice to be in the last cat.

    @constraint(dispatch_problem, [g in generators],  # initial condition on the startup category
    0 == sum(
        sum(delta[g, s, t] for t in periods if t>=max(1, generators_data[g]["startup"][s+1]["lag"] - generators_data[g]["time_down_t0"] + 1)
        && t<=min(generators_data[g]["startup"][s+1]["lag"] - 1, maximum(periods)))
        for s in startup_categories[g] if s < last(startup_categories[g]))
    )

    @constraint(dispatch_problem, [g in generators, t in periods],
    prod[g, t] == sum(pwl_prod[g, l, t] * (generators_data[g]["piecewise_production"][l]["mw"] - generators_data[g]["piecewise_production"][1]["mw"]) for l in pwl_points[g])
    )

    @constraint(dispatch_problem, [g in generators, t in periods],
    cost[g, t] == sum(pwl_prod[g, l, t] * (generators_data[g]["piecewise_production"][l]["cost"] - generators_data[g]["piecewise_production"][1]["cost"]) for l in pwl_points[g])
    )

    @constraint(dispatch_problem, [g in generators, t in periods],
    commit[g, t] == sum(pwl_prod[g, l, t] for l in pwl_points[g])
    )

    return dispatch_problem
end


function solvePrimalDispatch(data)
    # Extract data
    generators = data["generators"]
    generators_data = data["generators_data"]
    periods = data["periods"]
    demand = data["demand"]

    # Solve the primal dispatch
    println("------------ Solving the dispatch primal problem")
    start_time = time()
    dispatch_problem = dispatchProblem(generators, periods, generators_data, demand)
    #set_optimizer_attribute(dispatch_problem, "OutputFlag", 0)
    optimize!(dispatch_problem)
    println("TERMINATION STATUS: $(termination_status(dispatch_problem))")
    println("The OPTIMUM COST is: $(objective_value(dispatch_problem))")
    elapsed = time() - start_time

    # Store dispatch decisions
    dispatch_prod = value.(dispatch_problem[:prod])
    dispatch_commit = value.(dispatch_problem[:commit])
    dispatch_startup = value.(dispatch_problem[:startup])
    dispatch_shutdown = value.(dispatch_problem[:shutdown])
    dispatch_delta = value.(dispatch_problem[:delta])
    dispatch_cost = value.(dispatch_problem[:total_cost])
    
    aic_solution = aicPricing2(generators, periods, generators_data, demand, dispatch_prod, 
        dispatch_commit, dispatch_cost, dispatch_startup, dispatch_shutdown, dispatch_delta)

    ip_solution = ipPricing(dispatch_problem, generators, periods, generators_data, dispatch_prod, 
        dispatch_commit, dispatch_cost)

    pjm_solution = pjmPricing(dispatch_problem, generators, periods, generators_data, dispatch_prod, 
        dispatch_commit, dispatch_cost)

    mmwp_solution = mmwpPricing(generators, periods, generators_data, demand, dispatch_prod, dispatch_commit, 
        dispatch_cost, pjm_solution["PJM_prices"])

    #aic_solution = aicPricing(dispatch_problem, generators, periods, generators_data, dispatch_prod, 
    #    dispatch_commit, dispatch_cost, dispatch_startup)

    
    primal_dispatch = Dict("dispatch_prod" => dispatch_prod, "dispatch_commit" => dispatch_commit,
        "dispatch_cost" => dispatch_cost, "IP_prices" => ip_solution["IP_prices"],
        "IP_uplifts" => ip_solution["IP_uplifts"], "PJM_prices" => pjm_solution["PJM_prices"],
        "PJM_uplifts" => pjm_solution["PJM_uplifts"], 
        "MMWP_prices"=>mmwp_solution["MMWP_prices"], "MMWP_uplifts" => mmwp_solution["MMWP_uplifts"],
        "MMWP_prices2"=>mmwp_solution["MMWP_prices2"], "MMWP_uplifts2" => mmwp_solution["MMWP_uplifts2"],
        "MMWP_prices3"=>mmwp_solution["MMWP_prices3"], "MMWP_uplifts3" => mmwp_solution["MMWP_uplifts3"],
        "AIC_prices" => aic_solution["AIC_prices"], "AIC_uplifts" => aic_solution["AIC_uplifts"], "AIC_cost" => aic_solution["AIC_cost"],
        "CPU time" => elapsed)
    return primal_dispatch
end


function ipPricing(model, generators, periods, generators_data,
    dispatch_prod, dispatch_commit, dispatch_cost)
    # Get the O'Neill prices from the dispatch model "model"
    println("--- Computing (IP) O'Neill prices...")
    println("Fixing the integer variables...")
    # Fix the values of the binary variables
    startup_categories = Dict(g => 1:length(gen["startup"]) for (g,gen) in generators_data)
    for g in generators, t in periods
        fix(model[:commit][g,t], round(value(model[:commit][g,t]),digits=1); force = true)
        fix(model[:startup][g,t], round(value(model[:startup][g,t]),digits=1); force = true)
        fix(model[:shutdown][g,t], round(value(model[:shutdown][g,t]),digits=1); force = true)
        unset_binary(model[:commit][g,t])
        unset_binary(model[:startup][g,t])
        unset_binary(model[:shutdown][g,t])
        for s in startup_categories[g]
            fix(model[:delta][g,s,t], round(value(model[:delta][g,s,t]),digits=1); force = true)
            unset_binary(model[:delta][g,s,t])
        end
    end

    println("Solving the convex pricing problem")
    #set_optimizer_attribute(dispatch_problem, "Method", 0)
    optimize!(model)
    println(termination_status(model))
    println(primal_status(model))
    println(dual_status(model))
    println("----- IP (O'Neill) prices are:")
    ip_prices = dual.(model[:MC_cons])
    println(ip_prices)

    # compute the uplifts needed for IP pricing
    println("Computing the uplifts needed with IP pricing...")
    uplifts = 0.0
    @showprogress  for g in generators
        #println("-> Generator $g")
        subproblem = createSubProblem(generators_data[g], periods, ip_prices)
        optimize!(subproblem)
        uplifts += computeUplifts(dispatch_prod[g,:], dispatch_commit[g,:], dispatch_cost[g], ip_prices,
            generators_data[g], periods, objective_value(subproblem))
    end
    println("----- IP (O'Neill) uplifts are: $uplifts")
    return Dict("IP_prices" => ip_prices, "IP_uplifts" => uplifts)
end


function pjmPricing(model, generators, periods, generators_data,
    dispatch_prod, dispatch_commit, dispatch_cost)
    # Get the PJM prices from the dispatch model "model"
    println("--- Computing PJM prices...")
    println("Relaxing the integer variables...")
    # Fix the values of the binary variables
    startup_categories = Dict(g => 1:length(gen["startup"]) for (g,gen) in generators_data)
    for g in generators, t in periods
        if is_fixed(model[:commit][g,t])
            unfix(model[:commit][g,t])
        end
        if is_binary(model[:commit][g,t])
            unset_binary(model[:commit][g,t])
        end
        set_upper_bound(model[:commit][g,t], 1.0)
        set_lower_bound(model[:commit][g,t], 0.0)

        if is_fixed(model[:startup][g,t])
            unfix(model[:startup][g,t])
        end
        if is_binary(model[:startup][g,t])
            unset_binary(model[:startup][g,t])
        end
        set_upper_bound(model[:startup][g,t], 1.0)
        set_lower_bound(model[:startup][g,t], 0.0)

        if is_fixed(model[:shutdown][g,t])
            unfix(model[:shutdown][g,t])
        end
        if is_binary(model[:shutdown][g,t])
            unset_binary(model[:shutdown][g,t])
        end
        set_upper_bound(model[:shutdown][g,t], 1.0)
        set_lower_bound(model[:shutdown][g,t], 0.0)
        for s in startup_categories[g]
            if is_fixed(model[:delta][g,s,t])
                unfix(model[:delta][g,s,t])
            end
            if is_binary(model[:delta][g,s,t])
                unset_binary(model[:delta][g,s,t])
            end
            set_upper_bound(model[:delta][g,s,t], 1.0)
            set_lower_bound(model[:delta][g,s,t], 0.0)
        end
    end

    println("Solving the convex pricing problem")
    set_optimizer_attribute(model, "OutputFlag", 1)
    optimize!(model)
    println(termination_status(model))
    println(primal_status(model))
    println(dual_status(model))
    println("----- PJM prices are:")
    pjm_prices = dual.(model[:MC_cons])
    println(pjm_prices)

    # compute the uplifts needed for PJM pricing
    println("Computing the uplifts needed with PJM pricing...")
    uplifts = 0.0
    @showprogress  for g in generators
        subproblem = createSubProblem(generators_data[g], periods, pjm_prices)
        optimize!(subproblem)
        uplifts += computeUplifts(dispatch_prod[g,:], dispatch_commit[g,:], dispatch_cost[g], pjm_prices,
            generators_data[g], periods, objective_value(subproblem))
    end
    println("----- PJM uplifts are: $uplifts")
    return Dict("PJM_prices" => pjm_prices, "PJM_uplifts" => uplifts)
end


# this is an older function: aicPricing2 should be prefered!
function aicPricing(model, generators, periods, generators_data,
    dispatch_prod, dispatch_commit, dispatch_cost, dispatch_startup)
    println("--- Computing AIC prices...")
    # Fix the upper bound on the binary variables
    startup_categories = Dict(g => 1:length(gen["startup"]) for (g,gen) in generators_data)
    for g in generators, t in periods
        #delete_upper_bound(model[:commit][g,t]) #JuMP.
        if is_fixed(model[:commit][g,t])
            unfix(model[:commit][g,t])
        end
        if is_binary(model[:commit][g,t])
            unset_binary(model[:commit][g,t])
        end
        if has_upper_bound(model[:commit][g,t])
            delete_upper_bound(model[:commit][g,t])
        end
        set_upper_bound(model[:commit][g,t], (dispatch_commit[g,t]+0.001))
        set_lower_bound(model[:commit][g,t], 0.0)

        if is_fixed(model[:startup][g,t])
            unfix(model[:startup][g,t])
        end
        if is_binary(model[:startup][g,t])
            unset_binary(model[:startup][g,t])
        end
        if has_upper_bound(model[:startup][g,t])
            delete_upper_bound(model[:startup][g,t])
        end
        set_upper_bound(model[:startup][g,t], (dispatch_startup[g,t]+0.001))
        set_lower_bound(model[:startup][g,t], 0.0)

        if is_fixed(model[:shutdown][g,t])
            unfix(model[:shutdown][g,t])
        end
        if is_binary(model[:shutdown][g,t])
            unset_binary(model[:shutdown][g,t])
        end
        if has_upper_bound(model[:shutdown][g,t])
            delete_upper_bound(model[:shutdown][g,t])
        end
        set_upper_bound(model[:shutdown][g,t], 1.0)
        set_lower_bound(model[:shutdown][g,t], 0.0)
        for s in startup_categories[g]
            if is_fixed(model[:delta][g,s,t])
                unfix(model[:delta][g,s,t])
            end
            if is_binary(model[:delta][g,s,t])
                unset_binary(model[:delta][g,s,t])
            end
            if has_upper_bound(model[:delta][g,s,t])
                delete_upper_bound(model[:delta][g,s,t])
            end
            set_upper_bound(model[:delta][g,s,t], 1.0)
            set_lower_bound(model[:delta][g,s,t], 0.0)
        end
        set_upper_bound(model[:prod][g,t], (dispatch_prod[g,t] + 0.1))
    end

    println("Solving the convex pricing problem")
    #set_optimizer_attribute(dispatch_problem, "Method", 0)
    optimize!(model)
    println(termination_status(model))
    println(primal_status(model))
    println(dual_status(model))
    println("----- AIC prices are:")
    aic_prices = dual.(model[:MC_cons])
    display(aic_prices)

    # compute the uplifts needed for AIC pricing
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
    return Dict("AIC_prices" => aic_prices, "AIC_uplifts" => uplifts)
end


# Conditions for being CONVEX generator:
#   - power_output_minimum <= 0.1 ()
#   - time_up_minimum = time_down_minimum = 0
#   - startup[1]["cost"]==0
# In all those cases: 
#   - ramp_startup_limit=ramp_startup_limit=0
#   - piecewise_production[1]["cost"]<=0.1
# The ramp_down_limit & ramp_up_limit are binding but they are not "non-convex" features
function convex_gen_list(generators, generators_data)
    convex_gen = []
    for g in generators
        if generators_data[g]["power_output_minimum"]<=0.01
            if generators_data[g]["time_down_minimum"]<=1
                if generators_data[g]["time_up_minimum"]<=1
                    if generators_data[g]["startup"][1]["cost"]<=0.1 # check there is no stratup cost
                        push!(convex_gen, g)
                    end
                end
            end
        end
    end
    println("There are $(length(convex_gen)) CONVEX generators, $(round(100*length(convex_gen)/length(generators))) % of the total generators")
    return convex_gen
end

function testToyExample(data)
    data = toy_data(data, ["GEN11", "GEN191", "GEN331"], 1:12)
    primal_dispatch = solvePrimalDispatch(data)
    println("O'Neill uplifts are: $(primal_dispatch["IP_prices"])")
    println("O'Neill uplifts are: $(primal_dispatch["IP_uplifts"])")
    plotDispatch(primal_dispatch, data["generators"], data["periods"], data["generators_data"], data["demand"])
end
