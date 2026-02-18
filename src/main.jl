#=
main:
- Julia version: 1.5.3
- Author: Nicolas
- Date: 2021-03-11
=#
using JuMP
import LinearAlgebra
using Printf
import Test
import Gurobi
using Plots
using DataFrames
#PyPlot()
gr(size = (1000, 600), legend = true)  # provide optional defaults
#Plots.scalefontsizes(2)

using StatsPlots
using JSON
using ProgressMeter
using CSV
using Statistics

const GUROBI_ENV = Gurobi.Env()  # this is to avoid having msgs from Gurobi all the time

include("lib_data.jl")
include("lib_plot.jl")
include("sub_problems.jl")
include("dispatch_problem.jl")
include("dw_approach.jl")
include("level_approach.jl")
include("innerRadius.jl")
include("mmwp.jl")
include("aic.jl")

ferc_test_cases = ["2015-02-01_hw", "2015-04-01_hw", "2015-05-01_hw", 
"2015-06-01_hw", "2015-07-01_lw", "2015-07-01_hw",
"2015-08-01_hw", "2015-09-01_lw", "2015-09-01_hw", "2015-10-01_lw",
"2015-12-01_hw"]
ferc_test_cases = ["2015-06-01_hw"] #["2015-09-01_lw"]
save_fig_opt = 1

#ferc_test_cases = ["2015-01-01_lw", "2015-01-01_hw", "2015-02-01_lw", "2015-02-01_hw",
# "2015-03-01_lw", "2015-03-01_hw", "2015-04-01_lw", "2015-04-01_hw", "2015-05-01_lw",
# "2015-05-01_hw", "2015-06-01_lw", "2015-06-01_hw", "2015-07-01_lw", "2015-07-01_hw",
# "2015-08-01_lw", "2015-08-01_hw", "2015-09-01_lw", "2015-09-01_hw", "2015-10-01_lw",
# "2015-10-01_hw", "2015-11-02_lw", "2015-11-02_hw", "2015-12-01_lw", "2015-12-01_hw"]

# Run the algorithm
for test_case in ferc_test_cases
    println("=======================================================")
    println("Solving FERC test case : $test_case")
    println("Loading the data...")
    data_file = "data/PowerGridLib/ferc/$test_case.json"
    data = load_data(data_file, 24)
    #open("2015-06-01_hw.json","w") do f
    #    JSON.print(f, data)
    #end
    #data = change_ramps(data, 0.5) # reduce the ramp limits of generators
    #data = change_commit0(data, 0.06) # increasing of 5% the num of gen commited in 0
    #data = reduce_data(data, 0.2)
    #data = reduce_data2(data, 500)
    #data = reduce_market_size(data, 0.8)
    #data = increase_market_size(data, 4)

    # This is to make the "generator sensitivity analysis"
    #selected_gen = JSON.parsefile("data/selected_gen2.json")
    #data = change_data1(data, selected_gen, 1)

    println("Data loaded.")
    #data = reduce_data(data, 0.1)
    #data = toy_data(data, ["GEN12", "GEN191", "GEN331"], 1:12)
    #testToyExample(data)
    primal_dispatch = solvePrimalDispatch(data)
    #writeDispatch(primal_dispatch, data["periods"], data["generators"], data["generators_data"], save_fig_opt, "out/$test_case")
    #plotDispatch(primal_dispatch, data["generators"], data["periods"], data["generators_data"], data["demand"], save_fig_opt, "out/$test_case")

    # Compute a non-convexities measure
    #inner_rad = computeInnerRadius(data)
    #primal_dispatch["NonConvexityMeasure"] = inner_rad

    #prices = Dict([t => 50.0 for t in data["periods"]])
    #println("Solving profit maximization for generator $gen")
    #testSubProblem(gen, data, prices)

    Level_results = DWcolumnGeneration(data, primal_dispatch, primal_dispatch["PJM_uplifts"], 1) #LevelApproach(data, primal_dispatch)
    #DW_results = DWcolumnGeneration(data, primal_dispatch, Level_results["Uplifts"])
    #algo_resutls = Dict(["Level approach" => Level_results])#,
    #                    "D-W approach" => DW_results])

    algo_resutls = Dict(["D-W approach" => DW_results])
    prices = Dict("IP" => primal_dispatch["IP_prices"],
                "ELMP" => primal_dispatch["PJM_prices"],
                "CHP" => Level_results["CHP price"],
                "MMWP" => primal_dispatch["MMWP_prices"],
                "MMWP2" => primal_dispatch["MMWP_prices2"],
                "MMWP3" => primal_dispatch["MMWP_prices3"],
                "AIC" => primal_dispatch["AIC_prices"])#,
    #            "D-W CHP prices" => DW_results["CHP price"])

    # Compute detailed LOC and profits per generator
    detailed_profits = compute_detailed_final_profits(data, primal_dispatch, prices)

    println("Saving the results...")
    save_dir_path = "out/$test_case"
    if isdir(save_dir_path)==0
        mkdir(save_dir_path)
    end

    # save detailed profits in JSON
    open(save_dir_path*"/detailed_profits.json","w") do f
        JSON.print(f, detailed_profits)
    end

    comparePrices(prices, save_fig_opt, save_dir_path)
    #plotUpliftsIter(algo_resutls, primal_dispatch["IP_uplifts"], primal_dispatch["PJM_uplifts"], save_fig_opt, save_dir_path)
    #plotMasterSizeIter(algo_resutls, save_fig_opt, save_dir_path)
    #plotPricesConvergenceIter(algo_resutls, save_fig_opt, save_dir_path) # DW results used as ref.
    #plotBoundsIter(algo_resutls, save_fig_opt, save_dir_path)
    #plotPricesVolatilityIter(algo_resutls, save_fig_opt, save_dir_path)
    summary_tab = writeRunSummary(algo_resutls, primal_dispatch, save_fig_opt, save_dir_path)

    #plotDispatch(primal_dispatch, data["generators"], data["periods"], data["generators_data"],
    #    data["demand"], save_fig_opt, save_dir_path)

    println("======= RUN SUMMARY : $summary_tab")
    println("======= Run terminates.")
    println("=======================================================")
end
