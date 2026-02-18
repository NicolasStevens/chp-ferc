#=
lib_plot:
- Julia version:
- Author: Nicolas
- Date: 2021-03-11
=#

function plotDispatch(primal_dispatch, generators, periods, generators_data,
    demand, save_fig_opt=0, save_path="")
    println(generators)
    gen_dispatch = [(primal_dispatch["dispatch_prod"][g,t]
    + primal_dispatch["dispatch_commit"][g,t] * generators_data[g]["power_output_minimum"]) for g in generators for t in periods]
    gen_dispatch = reshape(gen_dispatch, length(periods), length(generators))
    groupedbar(gen_dispatch,
            bar_position = :stack,
            bar_width=0.7,
            xticks=periods,
            label=reshape([i for i in generators], 1, length(generators)),
            title="Generator dispatch")
    plot!(demand, label="Demand", line=(true, 5), marker=:circle, legend=:best)
    if save_fig_opt==1
        savefig("$save_path/dispatch_results.png")
    end
end

function comparePrices(prices, save_fig_opt=0, save_path="")
    # prices is a dictionnary
    # save it a JSON
    open(save_path*"/prices.json","w") do f
        JSON.print(f, prices)
    end
    # make figure
    plot(left_margin = 5Plots.mm, top_margin = 5Plots.mm, bottom_margin = 5Plots.mm, xtickfontsize=14, ytickfontsize=14, xguidefontsize=14, yguidefontsize=14,legendfontsize=14, titlefontsize=14)
    for (pname, p) in prices
        periods = axes(p)[1]
        prices_val = [p[i] for i in periods]
        plot!(periods, prices_val, label=pname, line=(true, 5), marker=:circle, legend=:best)
    end
    xlabel!("Periods [h]")
    ylabel!("Price €/MWh")
    title!("Prices comparison")
    if save_fig_opt==1
        savefig("$save_path/final_prices_comp.png")
    end
end

function plotUpliftsIter(algos_output, oneill_uplifts, pjm_uplifts, save_fig_opt=0, save_path="")
    plot(yaxis=:log, xaxis=:log, left_margin = 5Plots.mm, top_margin = 5Plots.mm, bottom_margin = 5Plots.mm, xtickfontsize=14, ytickfontsize=14, xguidefontsize=14, yguidefontsize=14,legendfontsize=14, titlefontsize=14)
    iter_max = 0
    for (algo_name, output) in algos_output
        uplifts = output["uplifts_iter"]
        ireations = 1:length(uplifts)
        plot!(ireations, uplifts, label=algo_name, line=(true, 5), marker=:circle, markersize=5, legend=:best)
        iter_max = max(length(uplifts), iter_max)
    end
    # plot ONeill and PJM reference
    plot!(1:iter_max, [oneill_uplifts for i in 1:iter_max], label="O'Neill uplifts", line=(true, :dash, 4), legend=:best)
    plot!(1:iter_max, [pjm_uplifts for i in 1:iter_max], label="Primal uplifts", line=(true, :dash, 4), legend=:best)
    xlabel!("Iterations")
    ylabel!("Total Uplifts")
    title!("Uplifts convergence along the iterates")
    if save_fig_opt==1
        savefig("$save_path/uplifts_iterates.png")
    end
end

function plotMasterSizeIter(algos_output, save_fig_opt=0, save_path="")
    plot(top_margin = 5Plots.mm, bottom_margin = 5Plots.mm, xtickfontsize=14, ytickfontsize=14, xguidefontsize=14, yguidefontsize=14,legendfontsize=14, titlefontsize=14)
    keys_dic = [j for j in keys(algos_output)]
    for algo_name in reverse(keys_dic)
        output = algos_output[algo_name]
        cons_number = [i["cons"] for i in output["masterSize_iter"]]
        var_number = [i["var"] for i in output["masterSize_iter"]]
        ireations = 1:length(cons_number)
        plot!(ireations, cons_number, label="Num. of constraints: $algo_name", line=(true, 5), marker=:rect, markersize=5, legend=:topleft)
        plot!(ireations, var_number, label="Num. of variables: $algo_name", line=(true, 5), marker=:circle, markersize=5, legend=:topleft)
    end
    xlabel!("Iterations")
    ylabel!("")
    title!("Size of the Master program along the iterates")
    if save_fig_opt==1
        savefig("$save_path/master_size_iterates.png")
    end
end

function plotPricesConvergenceIter(algos_output, save_fig_opt=0, save_path="")
    plot(ylims = (0.0, 1.0), left_margin = 5Plots.mm, top_margin = 5Plots.mm, bottom_margin = 5Plots.mm, xtickfontsize=14, ytickfontsize=14, xguidefontsize=14, yguidefontsize=14,legendfontsize=14, titlefontsize=14)
    for (algo_name, output) in algos_output
        prices = output["prices_iter"]
        CHP_price = output["CHP price"]
        ireations = 1:length(prices)
        prices_distance = []
        for i in prices
            dist = sum([(i[j]-CHP_price[j])^2 for j in keys(i)])/sum([CHP_price[j]^2 for j in keys(i)])
            push!(prices_distance, round(sqrt(dist), digits=5))
        end
        plot!(ireations, prices_distance, label=algo_name, line=(true, 5), marker=:circle, markersize=5, legend=:best)
    end
    xlabel!("Iterations")
    ylabel!("Price relative distance")
    title!("Prices convergence along the iterates")
    if save_fig_opt==1
        savefig("$save_path/prices_convergence_iterates.png")
    end
end

function plotBoundsIter(algos_output, save_fig_opt=0, save_path="")
    plot(yaxis=:log, xaxis=:log, left_margin = 5Plots.mm, top_margin = 5Plots.mm, bottom_margin = 5Plots.mm, xtickfontsize=14, ytickfontsize=14, xguidefontsize=14, yguidefontsize=14,legendfontsize=14, titlefontsize=14)
    for (algo_name, output) in algos_output
        UB_iter = output["UB_iter"]
        LB_iter = output["LB_iter"]
        ireations = 1:length(UB_iter)
        rel_gap = round.((UB_iter - LB_iter)/abs(last(UB_iter)), digits=6)
        rel_gap = max.(rel_gap, 1e-6)  # to avoid a strict 0 that woud not work in log scale
        plot!(ireations, rel_gap, label=algo_name, line=(true, 5), marker=:circle, markersize=5, legend=:best)
    end
    xlabel!("Iterations")
    ylabel!("Relative gap: (UB-LB)/UB")
    title!("Convergence of the relative gap along the iterates")
    if save_fig_opt==1
        savefig("$save_path/bounds_convergence_iterates.png")
    end
end

function plotPricesVolatilityIter(algos_output, save_fig_opt=0, save_path="")
    for (algo_name, output) in algos_output
        prices = output["prices_iter"]
        CHP_price = output["CHP price"]
        ireations = 1:length(prices)
        counter = 0
        prices_distance = []
        for i in prices
            price_dif = round.([i[j]-CHP_price[j] for j in keys(i)]', digits=5)
            if counter==0
                prices_distance = price_dif
                counter +=1
            else
                prices_distance = [prices_distance; price_dif]
            end
        end
        periods = (1:size(prices_distance)[2])
        plot_box = boxplot([@sprintf("%02i", j) for j in periods], prices_distance'[:],
        legend=false, leg = false, ylims = (-50, 50))
        #display(plot_b)
        xlabel!("Periods")
        ylabel!("Price distance to CHP")
        title!("Prices volatility along the iterates: $algo_name")
        if save_fig_opt==1
            savefig(plot_box, "$save_path/prices_volatility_$algo_name.png")
        end
    end
end

function writeRunSummary(algos_output, primal_dispatch, save_fig_opt=0, save_path="")
    summary_tab = Dict()
    # include info from the algos
    for (algo_name, output) in algos_output
        Uplifts = output["Uplifts"]
        time = output["CPU time"]
        nIter = output["nIter"]
        status = output["status"]
        av_time_master = output["Av CPU time masters"]
        av_time_slaves = output["Av CPU time slaves"]

        summary_tab["$algo_name Uplifts"] = Uplifts
        summary_tab["$algo_name CPU time"] = time
        summary_tab["$algo_name nIter"] = nIter
        summary_tab["$algo_name status"] = status
        summary_tab["$algo_name av time masters"] = av_time_master
        summary_tab["$algo_name av time slaves"] = av_time_slaves
    end
    # include dispatch, O'Neill and PJM (primal) info
    summary_tab["IP uplifts"] = primal_dispatch["IP_uplifts"]
    summary_tab["PJM uplifts"] = primal_dispatch["PJM_uplifts"]
    summary_tab["MMWP uplifts"] = primal_dispatch["MMWP_uplifts"]
    summary_tab["MMWP uplifts2"] = primal_dispatch["MMWP_uplifts2"]
    summary_tab["MMWP uplifts3"] = primal_dispatch["MMWP_uplifts3"]
    summary_tab["AIC uplifts"] = primal_dispatch["AIC_uplifts"]
    summary_tab["AIC costs"] = primal_dispatch["AIC_cost"]
    summary_tab["Primal CPU time"] = primal_dispatch["CPU time"]
    summary_tab["Dispatch cost"] = sum([primal_dispatch["dispatch_cost"][i] for i in keys(primal_dispatch["dispatch_cost"])])
    # include the measures of non-convexities
    #summary_tab["CHP LOC UB 1"] = primal_dispatch["NonConvexityMeasure"]["LOC_UB1"]
    #summary_tab["CHP LOC UB 2"] = primal_dispatch["NonConvexityMeasure"]["LOC_UB2"]

    #summary_tab["D-W approach iter to reach Level uplifts"] = algos_output["D-W approach"]["D-W reach Level uplifts iter"]

    if save_fig_opt==1
        CSV.write("$save_path/summary_table.csv", summary_tab)
    end
    return summary_tab
end

function writeDispatch(primal_dispatch, periods, generators, generators_data, save_fig_opt=0, save_path="")
    dispatch_prod = primal_dispatch["dispatch_prod"]
    dispatch_commit = primal_dispatch["dispatch_commit"]
    df = DataFrame()
    df.gen = [g for g in generators for t in periods]
    df.time = [t for g in generators for t in periods]
    df.commit = [dispatch_commit[g,t] for g in generators for t in periods]
    df.prod = [(dispatch_prod[g,t] + dispatch_commit[g,t] * generators_data[g]["power_output_minimum"]) for g in generators for t in periods]

    if save_fig_opt==1
        CSV.write("$save_path/generators_dispatch.csv", df)
    end
    return nothing
end
