#=
sub_problems:
- Julia version: 1.5.3
- Author: Nicolas
- Date: 2023-01-11
=#

#
# This file is about computing an indicator of "non-convexity" of the agents subproblem.
#

#
# !!!! Actually there is a mistake here: the true program corresponds to a max min program, which is
# not correctly modelled here. So this function can be regarded as wrong.
#
function createInnerRadiusSubProblem(generators_data, periods)
    # Extract relevant data
    startup_categories = 1:length(generators_data["startup"])
    pwl_points = 1:length(generators_data["piecewise_production"])

    sub_problem = Model(() -> Gurobi.Optimizer(GUROBI_ENV)) # Model(Gurobi.Optimizer)
    set_optimizer_attribute(sub_problem, "OutputFlag", 0)

    # Generators variables
    # the non-convex variables
    @variable(sub_problem, commit[t in periods], Bin)
    @variable(sub_problem, startup[t in periods], Bin)
    @variable(sub_problem, shutdown[t in periods], Bin)
    @variable(sub_problem, 0 <= prod[t in periods])
    @variable(sub_problem, delta[s in startup_categories, t in periods], Bin)
    @variable(sub_problem, cost[t in periods])
    @variable(sub_problem, 0 <= pwl_prod[l in pwl_points, t in periods] <= 1)
    @variable(sub_problem, total_cost)

    # the convex variables
    @variable(sub_problem, 0 <= commit_con[t in periods] <= 1)
    @variable(sub_problem, 0 <= startup_con[t in periods] <= 1)
    @variable(sub_problem, 0 <= shutdown_con[t in periods] <= 1)
    @variable(sub_problem, 0 <= prod_con[t in periods])
    @variable(sub_problem, 0 <= delta_con[s in startup_categories, t in periods] <= 1)
    @variable(sub_problem, cost_con[t in periods])
    @variable(sub_problem, 0 <= pwl_prod_con[l in pwl_points, t in periods] <= 1)
    @variable(sub_problem, total_cost_con)

    # Objective
    @objective(sub_problem, Max,
        total_cost - total_cost_con
    )

    ################################################################################################
    # NON-CONVEX constraints
    ################################################################################################
    # force the non-convex prod to be at least the convex one
    @constraint(sub_problem, [t in periods],
        commit[t] >= commit_con[t]
    )

    @constraint(sub_problem, [t in periods],
        prod[t] >= prod_con[t]
    )

    @constraint(sub_problem,
        total_cost == sum(cost[t] + generators_data["piecewise_production"][1]["cost"] * commit[t]
        + sum(delta[s, t] * generators_data["startup"][s]["cost"] for s in startup_categories)
        for t in periods)
    )

    # Generator constraints
    @constraint(sub_problem, Pmax_cons1[t in periods],  # Pmax when startup
        prod[t] <= (generators_data["power_output_maximum"]
        - generators_data["power_output_minimum"]) * commit[t]
        - max(generators_data["power_output_maximum"]
        - generators_data["ramp_startup_limit"], 0.0) * startup[t]
    )

    @constraint(sub_problem, Pmax_cons2[t in periods, t2 in periods; t2-t==1],  # Pmax when shutdown
    prod[t] <= (generators_data["power_output_maximum"]
    - generators_data["power_output_minimum"]) * commit[t]
    - max(generators_data["power_output_maximum"]
    - generators_data["ramp_shutdown_limit"], 0.0) * shutdown[t2]
    )

    @constraint(sub_problem, [t1 in periods, t2 in periods; t2-t1==1],
        startup[t2] - shutdown[t2] == commit[t2] - commit[t1]
    )

    @constraint(sub_problem, [t in periods; t==1],
    startup[t] - shutdown[t] == commit[t] - generators_data["unit_on_t0"]
    )

    @constraint(sub_problem, [t in periods; t==1],
    generators_data["unit_on_t0"] *
    (generators_data["power_output_t0"] - generators_data["power_output_minimum"])
    <= generators_data["unit_on_t0"] *
    (generators_data["power_output_maximum"] - generators_data["power_output_minimum"])
    - max(generators_data["power_output_maximum"] - generators_data["ramp_shutdown_limit"], 0) * shutdown[t]
    )

    # min up and down time
    @constraint(sub_problem, min_up_time[t in periods; t>=min(generators_data["time_up_minimum"], maximum(periods))],
        sum(startup[t2] for t2 in periods
        if (t2 >= t - min(generators_data["time_up_minimum"], maximum(periods))+1 && t2<=t))
            <= commit[t]
    )

    @constraint(sub_problem, min_down_time[t in periods; t>=min(generators_data["time_down_minimum"], maximum(periods))],
        sum(shutdown[t2] for t2 in periods
        if (t2 >= t - min(generators_data["time_down_minimum"], maximum(periods))+1 && t2<=t))
            <= 1 - commit[t]
    )

    if generators_data["unit_on_t0"] == 1  # min up time if generator is on in t=0
        @constraint(sub_problem, min_up_time0,
            sum(commit[t] - 1 for t in periods
            if (t <= min(generators_data["time_up_minimum"]-generators_data["time_up_t0"],
                maximum(periods)))) == 0
        )
    else  # min down time if generator is off in t=0
        @constraint(sub_problem, min_down_time0,
            sum(commit[t] for t in periods
            if (t <= min(generators_data["time_down_minimum"]-generators_data["time_down_t0"],
                maximum(periods)))) == 0
        )
    end

    # ramp constraints
    @constraint(sub_problem, rampup[t1 in periods, t2 in periods; t2-t1==1],
        prod[t2] - prod[t1] <= generators_data["ramp_up_limit"]
    )

    @constraint(sub_problem, rampupinit[t in periods; t==1],
        prod[t] - generators_data["unit_on_t0"] *
        (generators_data["power_output_t0"] - generators_data["power_output_minimum"])
        <= generators_data["ramp_up_limit"] # initial condition
    )

    @constraint(sub_problem, rampdown[t1 in periods, t2 in periods; t2-t1==1],
        - prod[t2] + prod[t1] <= generators_data["ramp_down_limit"]
    )

    @constraint(sub_problem, rampdowninit[t in periods; t==1],
        - prod[t] + generators_data["unit_on_t0"] *
        (generators_data["power_output_t0"] - generators_data["power_output_minimum"])
        <= generators_data["ramp_down_limit"] # initial condition
    )

    # must-run constraint
    @constraint(sub_problem, must_run[t in periods],
        commit[t] >= generators_data["must_run"]
    )

    # cost structure
    @constraint(sub_problem, [t in periods],
    startup[t] == sum(delta[s, t] for s in startup_categories)  # the startup must be of one category
    )

    @constraint(sub_problem, [t in periods, s in startup_categories; s < last(startup_categories) && t >= generators_data["startup"][s+1]["lag"]],
    delta[s, t] <= sum(shutdown[t2] for t2 in periods
    if (t2 <= t-generators_data["startup"][s]["lag"]) && (t2 >= t-generators_data["startup"][s+1]["lag"]+1)) # find the right startup category
    ) # note that this constraint does not consraint the last category, which makes sense as if all the other categories are set to 0, then there is no choice to be in the last cat.

    @constraint(sub_problem,  # initial condition on the startup category
    0 == sum(
        sum(delta[s, t] for t in periods if t>=max(1, generators_data["startup"][s+1]["lag"] - generators_data["time_down_t0"] + 1)
        && t<=min(generators_data["startup"][s+1]["lag"] - 1, maximum(periods)))
        for s in startup_categories if s < last(startup_categories))
    )

    @constraint(sub_problem, [t in periods],
    prod[t] == sum(pwl_prod[l, t] * (generators_data["piecewise_production"][l]["mw"] - generators_data["piecewise_production"][1]["mw"]) for l in pwl_points)
    )

    @constraint(sub_problem, [t in periods],
    cost[t] == sum(pwl_prod[l, t] * (generators_data["piecewise_production"][l]["cost"] - generators_data["piecewise_production"][1]["cost"]) for l in pwl_points)
    )

    @constraint(sub_problem, [t in periods],
    commit[t] == sum(pwl_prod[l, t] for l in pwl_points)
    )

    ################################################################################################
    # NON-CONVEX constraints
    ################################################################################################

    @constraint(sub_problem,
        total_cost_con == sum(cost_con[t] + generators_data["piecewise_production"][1]["cost"] * commit_con[t]
        + sum(delta_con[s, t] * generators_data["startup"][s]["cost"] for s in startup_categories)
        for t in periods)
    )

    # Generator constraints
    @constraint(sub_problem, Pmax_cons1_con[t in periods],  # Pmax when startup
        prod_con[t] <= (generators_data["power_output_maximum"]
        - generators_data["power_output_minimum"]) * commit_con[t]
        - max(generators_data["power_output_maximum"]
        - generators_data["ramp_startup_limit"], 0.0) * startup_con[t]
    )

    @constraint(sub_problem, Pmax_cons2_con[t in periods, t2 in periods; t2-t==1],  # Pmax when shutdown
    prod_con[t] <= (generators_data["power_output_maximum"]
    - generators_data["power_output_minimum"]) * commit_con[t]
    - max(generators_data["power_output_maximum"]
    - generators_data["ramp_shutdown_limit"], 0.0) * shutdown_con[t2]
    )

    @constraint(sub_problem, [t1 in periods, t2 in periods; t2-t1==1],
        startup_con[t2] - shutdown_con[t2] == commit_con[t2] - commit_con[t1]
    )

    @constraint(sub_problem, [t in periods; t==1],
    startup_con[t] - shutdown_con[t] == commit_con[t] - generators_data["unit_on_t0"]
    )

    @constraint(sub_problem, [t in periods; t==1],
    generators_data["unit_on_t0"] *
    (generators_data["power_output_t0"] - generators_data["power_output_minimum"])
    <= generators_data["unit_on_t0"] *
    (generators_data["power_output_maximum"] - generators_data["power_output_minimum"])
    - max(generators_data["power_output_maximum"] - generators_data["ramp_shutdown_limit"], 0) * shutdown_con[t]
    )

    # min up and down time
    @constraint(sub_problem, min_up_time_con[t in periods; t>=min(generators_data["time_up_minimum"], maximum(periods))],
        sum(startup_con[t2] for t2 in periods
        if (t2 >= t - min(generators_data["time_up_minimum"], maximum(periods))+1 && t2<=t))
            <= commit_con[t]
    )

    @constraint(sub_problem, min_down_time_con[t in periods; t>=min(generators_data["time_down_minimum"], maximum(periods))],
        sum(shutdown_con[t2] for t2 in periods
        if (t2 >= t - min(generators_data["time_down_minimum"], maximum(periods))+1 && t2<=t))
            <= 1 - commit_con[t]
    )

    if generators_data["unit_on_t0"] == 1  # min up time if generator is on in t=0
        @constraint(sub_problem, min_up_time0_con,
            sum(commit_con[t] - 1 for t in periods
            if (t <= min(generators_data["time_up_minimum"]-generators_data["time_up_t0"],
                maximum(periods)))) == 0
        )
    else  # min down time if generator is off in t=0
        @constraint(sub_problem, min_down_time0_con,
            sum(commit_con[t] for t in periods
            if (t <= min(generators_data["time_down_minimum"]-generators_data["time_down_t0"],
                maximum(periods)))) == 0
        )
    end

    # ramp constraints
    @constraint(sub_problem, rampup_con[t1 in periods, t2 in periods; t2-t1==1],
        prod_con[t2] - prod_con[t1] <= generators_data["ramp_up_limit"]
    )

    @constraint(sub_problem, rampupinit_con[t in periods; t==1],
        prod_con[t] - generators_data["unit_on_t0"] *
        (generators_data["power_output_t0"] - generators_data["power_output_minimum"])
        <= generators_data["ramp_up_limit"] # initial condition
    )

    @constraint(sub_problem, rampdown_con[t1 in periods, t2 in periods; t2-t1==1],
        - prod_con[t2] + prod_con[t1] <= generators_data["ramp_down_limit"]
    )

    @constraint(sub_problem, rampdowninit_con[t in periods; t==1],
        - prod_con[t] + generators_data["unit_on_t0"] *
        (generators_data["power_output_t0"] - generators_data["power_output_minimum"])
        <= generators_data["ramp_down_limit"] # initial condition
    )

    # must-run constraint
    @constraint(sub_problem, must_run_con[t in periods],
        commit_con[t] >= generators_data["must_run"]
    )

    # cost structure
    @constraint(sub_problem, [t in periods],
    startup_con[t] == sum(delta_con[s, t] for s in startup_categories)  # the startup must be of one category
    )

    @constraint(sub_problem, [t in periods, s in startup_categories; s < last(startup_categories) && t >= generators_data["startup"][s+1]["lag"]],
    delta_con[s, t] <= sum(shutdown_con[t2] for t2 in periods
    if (t2 <= t-generators_data["startup"][s]["lag"]) && (t2 >= t-generators_data["startup"][s+1]["lag"]+1)) # find the right startup category
    ) # note that this constraint does not consraint the last category, which makes sense as if all the other categories are set to 0, then there is no choice to be in the last cat.

    @constraint(sub_problem,  # initial condition on the startup category
    0 == sum(
        sum(delta_con[s, t] for t in periods if t>=max(1, generators_data["startup"][s+1]["lag"] - generators_data["time_down_t0"] + 1)
        && t<=min(generators_data["startup"][s+1]["lag"] - 1, maximum(periods)))
        for s in startup_categories if s < last(startup_categories))
    )

    @constraint(sub_problem, [t in periods],
    prod_con[t] == sum(pwl_prod_con[l, t] * (generators_data["piecewise_production"][l]["mw"] - generators_data["piecewise_production"][1]["mw"]) for l in pwl_points)
    )

    @constraint(sub_problem, [t in periods],
    cost_con[t] == sum(pwl_prod_con[l, t] * (generators_data["piecewise_production"][l]["cost"] - generators_data["piecewise_production"][1]["cost"]) for l in pwl_points)
    )

    @constraint(sub_problem, [t in periods],
    commit_con[t] == sum(pwl_prod_con[l, t] for l in pwl_points)
    )

    return sub_problem
end


function computeInnerRadius(data)
    generators = data["generators"]
    generators_data = data["generators_data"]
    periods = data["periods"]

    inner_radius = Dict(g=>Inf for g in generators)
    for g in generators
        model = createInnerRadiusSubProblem(generators_data[g], periods)
        optimize!(model)
        inner_radius[g] = objective_value(model)
    end
    display(inner_radius)
    inner_radius_2 = [inner_radius[g] for g in generators]
    LOC_UB1 = length(periods)*maximum(inner_radius_2)
    LOC_UB2 = sum(sort(inner_radius_2,rev=true)[1:24])
    println("The maximum radius is $(maximum([inner_radius[g] for g in generators]))")
    println("Upper Bound 1 on LOC is $LOC_UB1")
    println("Upper Bound 2 on LOC is $LOC_UB2")
    return Dict("inner_radius"=>inner_radius, "LOC_UB1"=>LOC_UB1, "LOC_UB2"=>LOC_UB2)
end


#
# This is the correct function that computes an approximation of the rho: a feasible
# schedule can be recovered from an infeasible one by just starting up the plant in t=1 
# and then running it at the minimum for the 24 hours.
#
function estimateNonConvexMeasure(data)
    measure_nonconv = Dict(g=>0.0 for g in data["generators"])
    for g in data["generators"]
        # two cases: either the unit is initially on, or it is not
        if data["generators_data"][g]["unit_on_t0"]==1
            measure_nonconv[g] = 24 * new_data["generators_data"][g]["piecewise_production"][1]["cost"]
        else # in this case we need to add the startup cost
            measure_nonconv[g] =  24 * new_data["generators_data"][g]["piecewise_production"][1]["cost"]
            find_startup = 0
            for i in 1:length(data["generators_data"][g]["startup"])
                if new_data["generators_data"][g]["time_down_t0"] <= data["generators_data"][g]["startup"][i]["lag"] && find_startup==0
                    measure_nonconv[g] = measure_nonconv[g] + data["generators_data"][g]["startup"][i]["cost"]
                    find_startup = 1
                end
            end
        end
    end
    measure_nonconv2 = [measure_nonconv[g] for g in data["generators"]]
    println("The maximum radius is $(maximum([measure_nonconv[g] for g in data["generators"]]))")
    println("Upper Bound 1 on LOC is $(length(data["periods"])*maximum([measure_nonconv[g] for g in data["generators"]]))")
    println("Upper Bound 2 on LOC is $(sum(sort(measure_nonconv2,rev=true)[1:24]))")
    #println("0-.25-.5-.75-1 Quartiles are $(quantile([round(measure_nonconv[g]) for g in keys(measure_nonconv)]))")
    return measure_nonconv
end
