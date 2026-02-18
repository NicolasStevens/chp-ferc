#=
level_approach:
- Julia version: 1.5.3
- Author: Nicolas
- Date: 2021-03-11
=#
function createLevelMasterProblem(periods, generators, demand, all_cuts, cuts,
        cut_subgradient, cut_constant, prices_min, prices_max)
    master = Model(() -> Gurobi.Optimizer(GUROBI_ENV))
    set_optimizer_attribute(master, "OutputFlag", 0)
    # Variables
    @variable(master, prices_min[t] <= price[t in periods] <= prices_max[t])
    @variable(master, theta[generators])
    # Objective
    @objective(master, Max,
        sum(price[t] * demand[t] for t in periods)
        - sum(theta[g] for g in generators)
    )

    # Cut constraints
    @constraint(master, cut_constraints[g in generators, c in all_cuts; c in cuts[g]],
        theta[g] >= sum(price[t] * cut_subgradient[g][c][t] for t in periods) + cut_constant[g][c]
    )

    return master
end


function createLevelProjectionProblem(periods, generators, demand, all_cuts,
        cuts, cut_subgradient, cut_constant, alpha, UB, LB, old_price, prices_min, prices_max)
    projection = Model(() -> Gurobi.Optimizer(GUROBI_ENV))
    set_optimizer_attribute(projection, "OutputFlag", 0)
    set_optimizer_attribute(projection, "OptimalityTol", 1e-4)

    # Variables
    @variable(projection, prices_min[t] <= price[t in periods] <= prices_max[t])
    @variable(projection, theta[generators])
    # Objective
    @objective(projection, Min,
        sum((price[t] - old_price[t])^2 for t in periods)
    )
    # Constraints
    @constraint(projection,
        sum(price[t] * demand[t] for t in periods)
        - sum(theta[g] for g in generators) >= alpha * UB + (1-alpha) * LB
    )

    # Cut constraints
    @constraint(projection, cut_constraints[g in generators, c in all_cuts; c in cuts[g]],
        theta[g] >= sum(price[t] * cut_subgradient[g][c][t] for t in periods) + cut_constant[g][c]
    )

    return projection
end

function cutNeeded(cuts_gen, cut_constant_dict, cuts_subgradient_dict, new_cut_constant, new_cut_subgradient)
    # The function evaluates whether a cut is needed or not
    cut_tol = 1 # former was 0.001 we are talking about costs so it should not be too small...
    cut_cons_dif = minimum([abs(j - new_cut_constant) for (i,j) in cut_constant_dict])
    is_new = false
    if cut_cons_dif > cut_tol  # it means the new_cut_constant is really new
        is_new = true
    else
        cut_subgradient_dif = minimum([maximum([abs(new_cut_subgradient[k] - val_k) for (k, val_k) in j]) for (i,j) in cuts_subgradient_dict])
        if cut_subgradient_dif > cut_tol  # it means the new_cut_subgradient is really new
            is_new = true
        end
    end
    return is_new
end

function computeCutSubgradient(periods, gen, production)
    cut_subgradient = Dict(t => round(production[gen, t], digits=2) for t in periods)
    return cut_subgradient
end

function computeLBuplifts(dispatch_prod, dispatch_commit, dispatch_cost, price,
    generators_data, demand, periods, generators, theta)
    profit_LB = sum(theta[g] for g in generators)#-(sum(theta[g] for g in generators) - sum(demand[i][t]*price[i, t] for i in bus for t in periods))
    uplifts_LB = profit_LB - (sum(price[t] * (generators_data[g]["power_output_minimum"] * dispatch_commit[g,t] + dispatch_prod[g,t]) for g in generators for t in periods) - sum(dispatch_cost[g] for g in generators))
    return uplifts_LB
end

function computeLagragianFunction(periods, generators, demand, profit, price)
    lagrangian = sum(demand[t] * price[t] for t in periods) - sum(profit[g] for g in generators)
    return lagrangian
end

function LevelApproach(data, primal_dispatch)
    start_time = time()
    # Extract data and primal dispatch
    generators = data["generators"]
    generators_data = data["generators_data"]
    periods = data["periods"]
    demand = data["demand"]
    dispatch_prod = primal_dispatch["dispatch_prod"]
    dispatch_commit = primal_dispatch["dispatch_commit"]
    dispatch_cost = primal_dispatch["dispatch_cost"]

    println("------------ Level algorithm has started ------------")
    println("------- Initializing the data structures...")
    all_cuts = []
    cuts = Dict(g => [] for g in generators)
    cuts_subgradient = Dict(g => Dict{Int64, Dict{Int64,Float64}}() for g in generators)
    cuts_constant = Dict(g => Dict{Int64,Float64}() for g in generators)
    production = Dict{Tuple{String, Int64},Float64}(Dict([((g1, t),0.0) for g1 in generators for t in periods]))
    profit = Dict{String,Float64}(Dict([(g1,0.0) for g1 in generators]))
    prices_max = Containers.DenseAxisArray([300.0 for t in periods], periods)  # max box for the price
    prices_min = Containers.DenseAxisArray([-300.0 for t in periods], periods)  # min box for the price
    prices = Containers.DenseAxisArray([20.0 for t in periods], periods)  # Dummy starting prices

    println("------- Initializing the sub-problems...")
    Subproblems = Dict()
    @showprogress  for g in generators
        #println("-> Generator $g")
        Subproblems[g] = createSubProblem(generators_data[g], periods, prices)
    end

    println("------- Starting the iterative algorithm...")
    counter = 1
    iter_max = 120
    stopping_criteria = 0
    eps = 0.0001  # relative gap between UB and LB. Default should be 0.0001
    alpha = 0.2 # 0.2  # alpha parameter of the Level approach
    price_increment = 100
    uplifts_iterates = []
    prices_iterates = []
    UB_iterates = []
    LB_iterates = []
    masterSize_iterates = []
    push!(prices_iterates, prices)
    LB = -1e10
    UB = 1e10
    LB_uplifts = -1e10
    UB_uplifts = 1e10
    # this is to count the right type of master constraints
    cons_types_master = [(GenericAffExpr{Float64,VariableRef}, MOI.EqualTo{Float64}), (GenericAffExpr{Float64,VariableRef}, MOI.LessThan{Float64}), (GenericAffExpr{Float64,VariableRef}, MOI.GreaterThan{Float64})]
    master_av_times = 0.0
    slave_av_time = 0.0
    while counter <= iter_max && stopping_criteria==0
        println("------- Iteration $counter")
        if (counter % 10)==0 && (counter <=30)
            println("Changing the price box...")
            prices_min = round.(prices.-price_increment)
            prices_max = round.(prices.+price_increment)
            if counter==10 price_increment=50 end
            if counter==20 price_increment=25 end
        end

        uplifts = 0.0
        println("--- Solving SUBPROBLEMS")
        new_cuts = 0
        slave_time_start = time()
        @showprogress  for g in generators
            #println("-> Generator $g")
            updateObjectiveSubProblem!(Subproblems[g], prices, generators_data[g], periods)
            optimize!(Subproblems[g])
            for t in periods
               production[g,t] = generators_data[g]["power_output_minimum"] * value.(Subproblems[g][:commit])[t] + value.(Subproblems[g][:prod])[t]
            end
            profit[g] = objective_value(Subproblems[g])
            # Compute the uplifts
            uplifts += computeUplifts(dispatch_prod[g,:], dispatch_commit[g,:], dispatch_cost[g], prices,
                generators_data[g], periods, profit[g])
            # add cut
            new_cut_subgradient = computeCutSubgradient(periods, g, production)
            new_cut_constant = -value.(Subproblems[g][:total_cost])
            if counter==1
                cut_needed = true
            else
                cut_needed = cutNeeded(cuts[g], cuts_constant[g], cuts_subgradient[g], new_cut_constant, new_cut_subgradient)
            end
            if cut_needed==true
                new_cuts += 1
                push!(cuts[g], counter)
                cuts_constant[g][counter] = new_cut_constant
                cuts_subgradient[g][counter] = new_cut_subgradient
            end
        end
        slave_run_time = time() - slave_time_start
        slave_av_time = ((counter-1)/counter)*slave_av_time + (1/counter)*slave_run_time

        push!(all_cuts, counter)
        push!(uplifts_iterates, uplifts)
        println("$new_cuts new cuts added in the MASTER.")
        println("Total uplifts are: $uplifts.")
        if uplifts < UB_uplifts UB_uplifts=uplifts end
        println("Uplifts UB is: $UB_uplifts.")

        println("--- Solving MASTER PROBLEM")
        master = createLevelMasterProblem(periods, generators, demand, all_cuts,
            cuts, cuts_subgradient, cuts_constant, prices_min, prices_max)
        master_time_start = time()
        optimize!(master)
        master_run_time = time() - master_time_start
        println("Master solved in $master_run_time [s].")
        master_prices = value.(master[:price])
        #display(master_prices)
        # Store master size
        push!(masterSize_iterates, Dict(["var" => num_variables(master),
                                    "cons" => sum([num_constraints(master, i, j) for (i,j) in cons_types_master])])) #list_of_constraint_types(master)

        # Update Upper Bound
        UB = objective_value(master)
        push!(UB_iterates, UB)
        println("New upper bound : $UB")
        LB_uplifts = computeLBuplifts(dispatch_prod, dispatch_commit, dispatch_cost, master_prices,
            generators_data, demand, periods, generators, value.(master[:theta]))
        println("Uplifts LB is: $LB_uplifts.")

        # Update Lower Bound
        new_lagrangian = computeLagragianFunction(periods, generators, demand, profit, prices)
        if new_lagrangian >= LB
           LB = new_lagrangian
        end
        push!(LB_iterates, LB)

        # Check the stopping criteria
        rel_gap = (UB-LB)/abs(UB)
        println("Relative gap is $rel_gap")
        if rel_gap < eps
            stopping_criteria = 1
            break
        end

        println("--- Solving the PROJECTION PROBLEM")
        projection = createLevelProjectionProblem(periods, generators, demand, all_cuts,
            cuts, cuts_subgradient, cuts_constant, alpha, UB, LB, prices, prices_min, prices_max)
        proj_time_start = time()
        optimize!(projection)
        proj_run_time = time() - proj_time_start
        println("Projection solved in $proj_run_time [s].")
        # update the average time to compute master + projection
        master_av_times = ((counter-1)/counter)*master_av_times + (1/counter)*(proj_run_time+master_run_time)

        # Retrieve the new market prices
        prices = value.(projection[:price])
        println("Prices are: ")
        #display(prices)
        push!(prices_iterates, prices)

        counter += 1
    end
    #println(cuts_subgradient)
    #println(cuts_constant)
    elapsed = time() - start_time

    if stopping_criteria == 1
        println("The algorithm has converged to the convex hull prices.")
        status = "OPTIMUM"
    else
        println("The algorithm has NOT converged...")
        status = "NOT CONVERGED"
    end

    # Convex hull prices are not necessarly the last price: it is the price that minimize uplifts
    final_uplifts = minimum(uplifts_iterates)
    CHP_index = argmin(uplifts_iterates)
    CHP_price = prices_iterates[CHP_index]

    println("Elapsed time is $elapsed.")
    println("Average time per iterate to solve master is $master_av_times")
    println("-----------------------------------")
    println("The Convex Hull Prices are: $CHP_price")
    println("For a total uplifts of: $final_uplifts")
    println("-----------------------------------")
    println("The Uplifts are: $uplifts_iterates")
    println("The Lower bound sequence is: $LB_iterates")
    println("The Upper bound sequence is: $UB_iterates")
    println("The master problem size is: $masterSize_iterates")

    return Dict("CHP price" => CHP_price, "Uplifts" => final_uplifts, "CPU time" => elapsed,
    "nIter" => counter, "status" => status, "uplifts_iter" => uplifts_iterates,
    "prices_iter" => prices_iterates, "UB_iter" => UB_iterates, "LB_iter" => LB_iterates,
    "masterSize_iter" => masterSize_iterates, "Av CPU time masters" => master_av_times,
    "Av CPU time slaves"=>slave_av_time)
end
