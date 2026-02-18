#=
lib_data:
- Julia version: 1.5.3
- Author: Nicolas
- Date: 2021-03-11
=#

function scarfExample()
    generators = ["SMOKESTACK01", "SMOKESTACK02", "SMOKESTACK03", "HIGH_TECH01", "HIGH_TECH02", "MED_TECH01"]
    generators_data = Containers.DenseAxisArray([
            3.0 53.0 0.0 0.0 16.0 20.0 0;
            3.0 53.0 0.0 0.0 16.0 20.0 0;
            3.0 53.0 0.0 0.0 16.0 20.0 0;
            2.0 30.0 0.0 0.0  7.0  20.0 0;
            2.0 30.0 0.0 0.0  7.0  20.0 0;
            7.0 0.0  0.0 2.0  6.0  20.0 0
            ], generators, ["MC", "SC", "NLC", "Pmin", "Pmax", "Ramp", "UP"])
    periods = [1, 2]
    demand = Containers.DenseAxisArray(
        [30.0, 40.0],
        periods)

    data = Dict("generators" => generators, "generators_data" => generators_data, "periods" => periods,
        "demand" => demand)
    return data
end

function baldickExample()
    generators = ["U1", "U2"]
    generators_data = Containers.DenseAxisArray([
            60.0 0.0 0.0   0.0 100.0 120.0 0;
            56.0 0.0 600.0 0.0 100.0 60.0  0
            ], generators, ["MC", "SC", "NLC", "Pmin", "Pmax", "Ramp", "UP"])
    periods = [1, 2, 3]
    demand = Containers.DenseAxisArray(
        [70.0, 100.0, 170.0],
        periods)

    data = Dict("generators" => generators, "generators_data" => generators_data, "periods" => periods,
        "demand" => demand)
    return data
end

function load_data(data_file_path, max_periods=24)  # by default, make the case a 24h case
    data = JSON.parsefile(data_file_path)
    data["thermal_generators"]

    # create a generator set
    generators = keys(data["thermal_generators"])

    # create periods set
    periods = 1:min(data["time_periods"], max_periods)

    # gen data
    generators_data = data["thermal_generators"]

    # Need to aggregate demand and renewable production
    demand = data["demand"]
    net_demand = round.(demand - data["renewable_generators"]["AggregateWind"]["power_output_maximum"])
    net_demand = net_demand[periods] # truncate the demand if needed

    # we can drop the reserve
    data_processed = Dict("generators" => generators, "generators_data" => generators_data, "periods" => periods,
        "demand" => net_demand)
    return data_processed
end

function reduce_data(data, gen_percent) # reduce the amount of data (the percentage of gen)
    println("Reducing the data to $(100*gen_percent)%.")
    generators = data["generators"]
    generators_data = data["generators_data"]
    periods = data["periods"]
    demand = data["demand"]

    gen_num = length(generators)
    keep_ratio = Int64(round(gen_num*gen_percent))
    generators = collect(generators)[1:keep_ratio]
    generators_data = Dict([(g, generators_data[g]) for g in generators])
    # Need to reduce the demand
    new_demand = [gen_percent*d for d in demand]
    data_processed = Dict("generators" => generators, "generators_data" => generators_data, "periods" => periods,
        "demand" => new_demand)
    return data_processed
end

function reduce_data2(data, num_gen) # reduce the amount of data (the number of gen)
    println("Only keeping $num_gen generators.")
    generators = data["generators"]
    generators_data = data["generators_data"]
    periods = data["periods"]
    demand = data["demand"]
    gen_num = length(generators)
    gen_percent = num_gen/gen_num
    println("Reducing the data to $(100*gen_percent)%.")
    keep_ratio = Int64(num_gen)
    generators = collect(generators)[1:keep_ratio]
    println(generators)
    generators_data = Dict([(g, generators_data[g]) for g in generators])
    # Need to reduce the demand
    new_demand = [gen_percent*d for d in demand]
    data_processed = Dict("generators" => generators, "generators_data" => generators_data, "periods" => periods,
        "demand" => new_demand)
    return data_processed
end

"""
The function only keeps the number of generators given and then multiply them. It adjust the load
    accordingly
    - gen_names is a list of generators gen_names
    - data is a dict with the raw data
"""
function change_data1(data, gen_names, duplicate=1) # reduce the amount of data (the number of gen)
    println("Changing the data. Keeping $(length(gen_names)) generators and multiplying it by $duplicate.")
    periods = data["periods"]
    demand = data["demand"]
    if duplicate > 1
        generators = gen_names
        generators_data = Dict("$g-$i"=>data["generators_data"][g] for g in generators for i in 1:duplicate)
        generators = [g for g in keys(generators_data)]
    else
        generators = gen_names
        generators_data = Dict(g=>data["generators_data"][g] for g in generators)
    end
    println("There are now $(length(generators)) generators.")
    # reducing the load
    println("Reducing the load accordingly.")
    gen_num = length(data["generators"])
    gen_percent = length(generators)/gen_num
    new_demand = [gen_percent*d for d in demand]
    println("Average Load is $(mean(new_demand))")
    data_processed = Dict("generators" => generators, "generators_data" => generators_data, "periods" => periods,
        "demand" => new_demand)
    return data_processed
end

"""
The function reduces the market size by:
    - reducing the load (keep load_percent of load)
    - removing must-run constraints (or initial "on" generators)
"""
function reduce_market_size(data, load_percent) # reduce the market size (the load)
    generators = data["generators"]
    generators_data = data["generators_data"]
    periods = data["periods"]
    demand = data["demand"]
    println("Reducing the market size to $(100*load_percent)% of its actual load.")
    # Reducing the demand
    new_demand = [load_percent*d for d in demand]
    # Changing the generators data: set the must_run to 0 for all units
    # In the data, all the units that are initially on are so that they can be switch off immediately
    # (their initial production is at the min and they have been on for the min upt time)
    # So only need to change the must run constraint to make sure there are no infeasibilities...
    for g in generators
        generators_data[g]["must_run"] = 0
    end
    
    data_processed = Dict("generators" => generators, "generators_data" => generators_data, "periods" => periods,
        "demand" => new_demand)
    return data_processed
end


function increase_market_size(data, increase_size) # increase the market size (both the load and units)
    generators = [g for g in data["generators"]]
    display(generators)
    generators_init = [g for g in generators]
    generators_data = data["generators_data"]
    periods = data["periods"]
    demand = data["demand"]

    increase_size = Int(round(increase_size))
    println("Increasing the market size: multiplying by $increase_size")
    # Reducing the demand
    new_demand = [increase_size*d for d in demand]
    # duplicating generators
    for i in 2:increase_size
        new_generators = ["$g-$i" for g in generators_init]
        new_generators_data = Dict("$g-$i"=>generators_data[g] for g in generators_init)
        append!(generators, new_generators)
        merge!(generators_data, new_generators_data)
    end
    println("There are now $(length(generators)) generators in the market.")
    data_processed = Dict("generators" => generators, "generators_data" => generators_data, "periods" => periods,
        "demand" => new_demand)
    return data_processed
end

function toy_data(data, gen, period_subset) # reduce the amount of data (the number of gen)
    generators = data["generators"]
    generators_data = data["generators_data"]
    demand = data["demand"]

    periods = period_subset
    ratio = length(gen)/length(generators)
    generators = gen
    generators_data = Dict([(g, generators_data[g]) for g in gen])
    new_demand = [round(ratio*d) for d in demand]  # Need to reduce the demand
    new_demand = new_demand[periods]
    data_processed = Dict("generators" => generators, "generators_data" => generators_data, "periods" => periods,
        "demand" => new_demand)
    return data_processed
end

function change_commit0(data, inc_ratio = 0.05)
    total_gen = 0
    commited_gen = 0
    not_commited = []
    for (gen, gen_data) in data["generators_data"]
        total_gen += 1
        if gen_data["unit_on_t0"] == 1
            commited_gen+=1
        else
            push!(not_commited, gen)
        end
    end
    ratio_commited = commited_gen/total_gen
    println("There are $(round(100*ratio_commited, digits=2))% of the generators commited in t=0.")
    println("Increasing the number of commited generators of $(100*inc_ratio) %")
    num_add_gen = Int64(round(inc_ratio*total_gen))
    random_index = rand(1:length(not_commited), num_add_gen)
    gen_to_commit = not_commited[random_index]  # random selection of generators for which to change the commit0
    println("Turning $num_add_gen new generators on at time t0: $gen_to_commit")
    for g in gen_to_commit
        # need to change: unit_on_t0, time_up_t0 (=time_up_minimum), power_output_t0 (=power_output_minimum)
        data["generators_data"][g]["unit_on_t0"] = 1
        data["generators_data"][g]["time_up_t0"] = data["generators_data"][g]["time_up_minimum"]
        data["generators_data"][g]["power_output_t0"] = data["generators_data"][g]["power_output_minimum"]
    end
    return data
end


function change_ramps(data, recuce_percent)
    # reduce the ramp parameters to make ramp constraints more binding.
    println("Reducing the ramps of generators...")
    generators = data["generators"]
    generators_data = data["generators_data"]
    for g in generators
        generators_data[g]["ramp_up_limit"] = round((1 - recuce_percent) * generators_data[g]["ramp_up_limit"], digits=2)
        generators_data[g]["ramp_down_limit"] = round((1 - recuce_percent) * generators_data[g]["ramp_down_limit"], digits=2)
    end
    data["generators_data"] = generators_data
    return data
end
