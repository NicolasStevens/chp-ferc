#
# This file implements Minimize Make-Whole Payment (MMWP) Pricing (Madani & Papavasiliou, 2022).
# 

"""
The function implements the math program as in Madani and Papavasiliou 2023.
"""
function mmwpProblem(generators, periods, generators_data, demand, dispatch_prod, dispatch_commit, 
        dispatch_cost)
    mmwp_problem = Model(() -> Gurobi.Optimizer(GUROBI_ENV))
    #set_optimizer_attribute(mmwp_problem, "MIPGap", 1e-5)

    # Variables
    @variable(mmwp_problem, 0 <= k[generators] <=1)

    # Objective - minimize production cost
    @objective(mmwp_problem, Min,
        sum(dispatch_cost[g]*k[g] for g in generators) 
    )

    # Market-clearing constraint
    @constraint(mmwp_problem, MC_cons[t in periods],
        sum((generators_data[g]["power_output_minimum"] * dispatch_commit[g, t] + dispatch_prod[g, t])*k[g] for g in generators) == demand[t]
    )

    return mmwp_problem
end

"""
This function implements another minimum make-whole payment scheme, which minimizes the 2-norm of the prices.
"""
function mmwpProblem2(generators, periods, generators_data, dispatch_prod, dispatch_commit, dispatch_cost)
    mmwp_problem = Model(() -> Gurobi.Optimizer(GUROBI_ENV))
    #set_optimizer_attribute(mmwp_problem, "MIPGap", 1e-5)

    # Variables
    @variable(mmwp_problem, prices[periods])

    # Objective - minimize production cost
    @objective(mmwp_problem, Min,
           sum(prices[t]^2 for t in periods)  
    )

    # Ensure no MWP
    @constraint(mmwp_problem, no_MWP[g in generators],
       sum((generators_data[g]["power_output_minimum"] * dispatch_commit[g, t] + dispatch_prod[g, t])*prices[t] for t in periods) >= dispatch_cost[g]
    )

    return mmwp_problem
end

"""
This function implements a third minimum make-whole payment scheme, as in Bichler et al. 2022.
"""
function mmwpProblem3(generators, periods, generators_data, dispatch_prod, dispatch_commit, 
        dispatch_cost, PJM_prices)
    mmwp_problem = Model(() -> Gurobi.Optimizer(GUROBI_ENV))
    #set_optimizer_attribute(mmwp_problem, "MIPGap", 1e-5)

    # Variables
    @variable(mmwp_problem, prices[periods])

    # Objective - minimize production cost
    @objective(mmwp_problem, Min,
           sum((prices[t] - PJM_prices[t])^2 for t in periods)
    )

    # Ensure no MWP
    @constraint(mmwp_problem, no_MWP[g in generators],
       sum((generators_data[g]["power_output_minimum"] * dispatch_commit[g, t] + dispatch_prod[g, t])*prices[t] for t in periods) >= dispatch_cost[g]
    )

    return mmwp_problem
end


"""
Method that create and solve the opimization model for Minimize Make-Whole Payment Pricing.
    It computes three different MMWP prices:
    MMWPmethod = 1 : implement the pricing scheme from Madani and Papavasiliou (2022).
    MMWPmethod = 2 : implement the pricing scheme that penalize high prices.
    MMWPmethod = 2 : implement the pricing scheme that aims at being as closed as possible to ELMP.
"""
function mmwpPricing(generators, periods, generators_data, demand, dispatch_prod, 
        dispatch_commit, dispatch_cost, PJM_prices)
    # Get the MMWP prices from the dispatch model "model"
    println("--- Computing MMWP prices...")

    # First Approach
    println("Computing the MMWP prices as in Madani.")
    mmwp_problem = mmwpProblem(generators, periods, generators_data, demand, dispatch_prod, dispatch_commit, dispatch_cost)
    println("Solving the MMWP problem...")
    set_optimizer_attribute(mmwp_problem, "OutputFlag", 1)
    optimize!(mmwp_problem)
    println(termination_status(mmwp_problem))
    println(primal_status(mmwp_problem))
    println(dual_status(mmwp_problem))
    println("----- MMWP prices are:")
    mmwp_prices = dual.(mmwp_problem[:MC_cons])
    println(mmwp_prices)
    println("Computing the uplifts needed with MMWP pricing...")
    uplifts = 0.0
    @showprogress  for g in generators
        subproblem = createSubProblem(generators_data[g], periods, mmwp_prices)
        optimize!(subproblem)
        uplifts += computeUplifts(dispatch_prod[g,:], dispatch_commit[g,:], dispatch_cost[g], mmwp_prices,
            generators_data[g], periods, objective_value(subproblem))
    end
    println("----- MMWP uplifts are: $uplifts")

    # Second Approach
    println("Computing the MMWP prices with penalty on high prices.")
    mmwp_problem2 = mmwpProblem2(generators, periods, generators_data, dispatch_prod, dispatch_commit, dispatch_cost)
    println("Solving the MMWP problem...")
    set_optimizer_attribute(mmwp_problem2, "OutputFlag", 1)
    optimize!(mmwp_problem2)
    println(termination_status(mmwp_problem2))
    println(primal_status(mmwp_problem2))
    println(dual_status(mmwp_problem2))
    println("----- MMWP prices are:")
    mmwp_prices2 = value.(mmwp_problem2[:prices])
    println(mmwp_prices2)
    println("Computing the uplifts needed with MMWP pricing...")
    uplifts2 = 0.0
    @showprogress  for g in generators
        subproblem = createSubProblem(generators_data[g], periods, mmwp_prices2)
        optimize!(subproblem)
        uplifts2 += computeUplifts(dispatch_prod[g,:], dispatch_commit[g,:], dispatch_cost[g], mmwp_prices2,
            generators_data[g], periods, objective_value(subproblem))
    end
    println("----- MMWP uplifts are: $uplifts2")

    # Third Approach
    println("Computing the MMWP prices with penalty on high prices.")
    mmwp_problem3 = mmwpProblem3(generators, periods, generators_data, dispatch_prod, dispatch_commit, dispatch_cost, PJM_prices)
    println("Solving the MMWP problem...")
    set_optimizer_attribute(mmwp_problem3, "OutputFlag", 1)
    optimize!(mmwp_problem3)
    println(termination_status(mmwp_problem3))
    println(primal_status(mmwp_problem3))
    println(dual_status(mmwp_problem3))
    println("----- MMWP prices are:")
    mmwp_prices3 = value.(mmwp_problem3[:prices])
    println(mmwp_prices3)
    println("Computing the uplifts needed with MMWP pricing...")
    uplifts3 = 0.0
    @showprogress  for g in generators
        subproblem = createSubProblem(generators_data[g], periods, mmwp_prices3)
        optimize!(subproblem)
        uplifts3 += computeUplifts(dispatch_prod[g,:], dispatch_commit[g,:], dispatch_cost[g], mmwp_prices3,
            generators_data[g], periods, objective_value(subproblem))
    end
    println("----- MMWP uplifts are: $uplifts3")

    return Dict("MMWP_prices" => mmwp_prices, "MMWP_uplifts" => uplifts,
                "MMWP_prices2" => mmwp_prices2, "MMWP_uplifts2" => uplifts2,
                "MMWP_prices3" => mmwp_prices3, "MMWP_uplifts3" => uplifts3)
end

