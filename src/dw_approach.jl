#=
dw_approach:
- Julia version:  1.5.3
- Author: Nicolas
- Date: 2021-03-11
=#

function createDWMasterProblem(schedule_dispatch, schedule_cost, demand, generators, periods, schedules, all_schedules)
    master = Model(() -> Gurobi.Optimizer(GUROBI_ENV)) # Model(Gurobi.Optimizer)
    set_optimizer_attribute(master, "OutputFlag", 0)
    # Generators schedule variables
    @variable(master, 0 <= z[g = generators, s = all_schedules; s in schedules[g]] <= 1)
    @variable(master, 0 <= slack_pos[t in periods])
    @variable(master, 0 <= slack_neg[t in periods])

    VOLL = 1000.0  # penalty of violating MC constraint

    # Objective
    @objective(master, Min,
        sum(schedule_cost[g, s] * z[g, s] for g in generators, s in all_schedules if s in schedules[g])
        + sum(VOLL * slack_pos[t] + VOLL * slack_neg[t] for t in periods)
    )

    # Market-clearing constraint
    @constraint(master, MC_cons[t in periods],
        sum(z[g, s] * schedule_dispatch[g, s, t] for g in generators, s in all_schedules if s in schedules[g])
        + slack_pos[t] - slack_neg[t] == demand[t]
    )

    # Generator schedule constraint
    @constraint(master, schedule_cons[g in generators],
        sum(z[g, s] for s in all_schedules if s in schedules[g]) == 1
    )

    return master
end

#function computeScheduleCost(generators_data, prod, startup, commit, periods)
#    cost = sum((generators_data["MC"]) * prod[t] + generators_data["SC"] * startup[t]
#        + generators_data["NLC"] * commit[t] for t in periods)
#    return cost
#end

function computeReducedCost(profit, schedule_dual)
    reduced_cost = - profit - schedule_dual
    return reduced_cost
end


function DWcolumnGeneration(data, primal_dispatch, level_uplifts, run_till_end=0)
    start_time = time()
    # Extract data and primal dispatch
    generators = data["generators"]
    generators_data = data["generators_data"]
    periods = data["periods"]
    demand = data["demand"]
    dispatch_prod = primal_dispatch["dispatch_prod"]
    dispatch_commit = primal_dispatch["dispatch_commit"]
    dispatch_cost = primal_dispatch["dispatch_cost"]

    println("------------ Dantzig-Wolfe CG algorithm has started ------------")
    println("------- Initializing the data structures...")
    all_schedules = []
    schedules = Dict{String,Array{Int64,1}}(Dict([(g1,[]) for g1 in generators]))
    schedule_cost = Dict{Tuple{String, Int64},Float64}()  #Dict([((g1, s), 0.0) for g1 in generators for s in schedules[g]])
    schedule_dispatch = Dict{Tuple{String, Int64, Int64},Float64}()
    counter = 0
    push!(all_schedules, counter)

    uplifts_iterates = []
    prices_iterates = []
    UB_iterates = []
    LB_iterates = []
    masterSize_iterates = []
    prices = Containers.DenseAxisArray([20.0 for t in periods], periods)  # Dummy starting prices
    push!(prices_iterates, prices)
    println("------- Initializing the sub-problems...")
    Subproblems = Dict()
    uplifts = 0.0
    @showprogress for g in generators
        #print("Generator $g, ")
        Subproblems[g] = createSubProblem(generators_data[g], periods, prices)
        # solve problem
        #set_optimizer_attribute(Subproblems[g], "OutputFlag", 0)
        #set_optimizer_attribute(Subproblems[g], "LogToConsole", 0)
        optimize!(Subproblems[g])
        #println("TERMINATION STATUS: $(termination_status(Subproblems[g]))")

        # store schedule and cost
        prod = value.(Subproblems[g][:prod])
        commit = value.(Subproblems[g][:commit])
        cost = value.(Subproblems[g][:total_cost]) #computeScheduleCost(generators_data[g,:], prod, startup, commit, periods)

        push!(schedules[g], counter)
        schedule_cost[g, counter] = cost
        for t in periods
           schedule_dispatch[g, counter, t] = generators_data[g]["power_output_minimum"] * commit[t] + prod[t]
       end
       # Compute the uplifts
       uplifts += computeUplifts(dispatch_prod[g,:], dispatch_commit[g,:], dispatch_cost[g], prices,
           generators_data[g], periods, objective_value(Subproblems[g]))
    end
    push!(uplifts_iterates, uplifts)

    println("------- Starting the iterative algorithm...")
    iter_max = 120
    stopping_criteria = 0
    eps = -0.001  # epsilon precision for the reduced cost
    level_iter = iter_max
    counter += 1
    # this is to count the right type of master constraints
    cons_types_master = [(GenericAffExpr{Float64,VariableRef}, MOI.EqualTo{Float64}), (GenericAffExpr{Float64,VariableRef}, MOI.LessThan{Float64}), (GenericAffExpr{Float64,VariableRef}, MOI.GreaterThan{Float64})]
    master_av_times = 0.0
    slave_av_time = 0.0
    while counter <= iter_max && stopping_criteria==0
        println("------- Iteration $counter")
        println("--- Solving MASTER PROBLEM")
        master = createDWMasterProblem(schedule_dispatch, schedule_cost, demand, generators, periods,
            schedules, all_schedules)
        master_time_start = time()
        optimize!(master)
        master_run_time = time() - master_time_start
        println("Master solved in $master_run_time [s].")
        # update the average time to compute master + projection
        master_av_times = ((counter-1)/counter)*master_av_times + (1/counter)*master_run_time
        # store master size
        push!(masterSize_iterates, Dict(["var" => num_variables(master),
                                    "cons" => sum([num_constraints(master, i, j) for (i,j) in cons_types_master])])) #list_of_constraint_types(master)

        # Retrieve the market price
        prices = dual.(master[:MC_cons])
        #println("Prices are: $prices")
        push!(prices_iterates, prices)

        # Update Upper & Lower bounds
        UB = objective_value(master)
        push!(UB_iterates, UB)
        LB = sum(prices[t] * demand[t] for t in periods)
        println("Upper Bound is $UB.")

        # Solve the subproblems, check the reduced cost and store the relevant schedules
        stopping_criteria = 1  # Will be turned to 0 if a reduced cost is negative
        uplifts = 0.0
        push!(all_schedules, counter)
        println("--- Solving SUBPROBLEMS")
        new_schedules = 0
        slave_time_start = time()
        @showprogress for g in generators
            #println("-> Generator $g")
            updateObjectiveSubProblem!(Subproblems[g], prices, generators_data[g], periods)
            optimize!(Subproblems[g])
            #println("The profit of generator $g is: $(objective_value(Subproblems[g]))")
            # compute the reduced cost and if negative, store the schedule and cost
            reduced_cost = computeReducedCost(objective_value(Subproblems[g]), dual.(master[:schedule_cons])[g])
            #println("Reduced cost is $reduced_cost.")
            if reduced_cost < eps
                new_schedules += 1
                #println("Adding the new schedule into the master...")
                stopping_criteria = 0  # it means the algorithm needs to continue
                prod = value.(Subproblems[g][:prod])
                commit = value.(Subproblems[g][:commit])
                cost = value.(Subproblems[g][:total_cost])
                push!(schedules[g], counter)
                schedule_cost[g, counter] = cost
                for t in periods
                   schedule_dispatch[g, counter, t] = generators_data[g]["power_output_minimum"] * commit[t] + prod[t]
                end
                #println("The new schedule is: $schedule_dispatch ")
            end
            # Compute the uplifts
            uplifts += computeUplifts(dispatch_prod[g,:], dispatch_commit[g,:], dispatch_cost[g], prices,
                generators_data[g], periods, objective_value(Subproblems[g]))
            LB -= objective_value(Subproblems[g])
        end
        slave_run_time = time() - slave_time_start
        slave_av_time = ((counter-1)/counter)*slave_av_time + (1/counter)*slave_run_time
        println("$new_schedules new schedules added to the master problem.")
        push!(LB_iterates, LB)
        println("Uplifts are: $uplifts")
        push!(uplifts_iterates, uplifts)
        if uplifts <= level_uplifts  && level_iter == iter_max
            println("D-W approach has reached the same uplifts as the Level approach.")
            level_iter = counter+1
            if run_till_end==0 stopping_criteria=1 end
        end
        counter += 1
    end
    elapsed = time() - start_time

    if stopping_criteria == 1
        println("The algorithm has converged to the convex hull prices.")
        status = "OPTIMUM"
    else
        println("The algorithm has NOT converged...")
        status = "NOT CONVERGED"
    end
    final_uplifts = minimum(uplifts_iterates)
    println("Elapsed time is $elapsed.")
    println("Average time per iterate to solve master is $master_av_times")
    println("-----------------------------------")
    println("The Convex Hull Prices are: $prices")
    println("For a total uplifts of: $final_uplifts")
    println("-----------------------------------")
    println("The Uplifts are: $uplifts_iterates")
    println("The Lower bound sequence is: $LB_iterates")
    println("The Upper bound sequence is: $UB_iterates")
    println("The master problem size is: $masterSize_iterates")

    return Dict("CHP price" => prices, "Uplifts" => final_uplifts, "CPU time" => elapsed,
    "nIter" => counter, "status" => status, "uplifts_iter" => uplifts_iterates,
    "prices_iter" => prices_iterates, "UB_iter" => UB_iterates, "LB_iter" => LB_iterates,
    "masterSize_iter" => masterSize_iterates, "D-W reach Level uplifts iter" => level_iter,
    "Av CPU time masters" => master_av_times, "Av CPU time slaves"=>slave_av_time)
end
