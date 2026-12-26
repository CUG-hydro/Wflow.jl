@testitem "unit: river batches with a reservoir and tributary" begin
    using Graphs: DiGraph, add_edge!

    n = 35
    graph = DiGraph(n)
    for (u, v) in ((1, 34), (33, 34), (34, 35))
        add_edge!(graph, u, v)
    end
    # The reservoir at 34 writes its release directly into 35. This edge
    # must constrain the batch schedule even though row 35 has no sources.
    rows = [Int[] for _ in 1:n]
    rows[34] = [1, 33]
    ids = zeros(Int, n)
    ids[34] = 1
    network = Wflow.NetworkRiver(;
        graph, order = collect(1:n), upstream_nodes = rows, reservoir_indices = ids,
        order_of_subdomains = [[1]], order_subdomain = [collect(1:n)],
        subdomain_indices = [collect(1:n)],
    )
    @test Wflow.wave_batches(network) == [collect(1:33), [34], [35]]
    reservoir = Wflow.ReservoirModel(;
        boundary_conditions = Wflow.ReservoirBC(;
            n = 1, external_inflow = [-0.1], precipitation = [0.0], evaporation = [0.0],
            inflow_overland = [0.0], inflow_subsurface = [0.02],
        ),
        parameters = Wflow.ReservoirParameters(;
            id = [1], storage_curve_type = [Wflow.ReservoirProfileType.linear],
            outflow_curve_type = [Wflow.ReservoirOutflowType.simple],
            area = [1.5e6], maximum_release = [24.0], demand = [3.0],
            target_minimum_fraction = [0.075], target_full_fraction = [0.75],
            maximum_storage = [6.2e7],
        ),
        variables = Wflow.ReservoirVariables(;
            waterlevel = [30.0], storage = [4.5e7], outflow_obs = [NaN],
        ),
    )
    plan = Wflow.river_batch_plan(network, reservoir)
    if !isnothing(plan)
        domain = Wflow.DomainRiver(;
            network,
            parameters = Wflow.RiverParameters(;
                flow_width = fill(90.0, n), flow_length = fill(1000.0, n),
            ),
        )
        a = Wflow.RiverFlowModel(;
            routing_method = Wflow.KinematicWave(),
            timestepping = Wflow.TimeStepping(; use_halley = true),
            boundary_conditions = Wflow.RiverFlowBC(; n, reservoir),
            parameters = Wflow.RiverFlowParameters(;
                flow = Wflow.ManningFlowParameters(fill(0.03, n), fill(0.01, n), fill(91.0, n)),
                bankfull_depth = ones(n), bankfull_storage = fill(9.0e4, n),
            ),
            variables = Wflow.RiverFlowVariables(; n, q = fill(0.5, n)),
            allocation = Wflow.NoAllocationRiverModel(n), floodplain = nothing,
        )
        b = deepcopy(a)
        Wflow.Libdl.dlopen(plan.path) do handle
            kernel = Wflow.Libdl.dlsym(handle, :wave_batch)
            chain = Wflow.Libdl.dlsym(handle, :wave_chain; throw_error = false)
            if !isnothing(chain)
                c = deepcopy(a)
                d = deepcopy(a)
                for _ in 1:24
                    Wflow.kinwave_river_update!(c, domain, 300.0)
                end
                Wflow.batch_river_chain!(d, domain, 300.0, 24, plan, chain)
                for field in (:q, :qin, :h, :storage, :q_cumulative, :qin_cumulative)
                    @test getfield(c.variables, field) ≈ getfield(d.variables, field) rtol = 1.0e-12
                end
                @test c.boundary_conditions.reservoir.variables.storage ≈
                    d.boundary_conditions.reservoir.variables.storage
            end
            for dt in (300.0, 300.0, 150.0)
                Wflow.kinwave_river_update!(a, domain, dt)
                Wflow.batch_river_step!(b, domain, dt, plan, kernel)
                for field in (:q, :qin, :h, :storage, :q_cumulative, :qin_cumulative)
                    @test getfield(a.variables, field) ≈ getfield(b.variables, field) rtol = 1.0e-12
                end
                @test b.variables.qin[35] == only(b.boundary_conditions.reservoir.variables.outflow)
                @test a.boundary_conditions.reservoir.variables.storage ≈
                    b.boundary_conditions.reservoir.variables.storage
            end
        end
    end
end

@testitem "unit: river diagonal sweep and late fallback" begin
    using Graphs: DiGraph, add_edge!

    # Two tributaries join at 35, followed by a long serial channel.
    n = 83
    graph = DiGraph(n)
    rows = [Int[] for _ in 1:n]
    for node in 3:n
        sources = node == 35 ? [34, 33] : [node <= 34 ? node - 2 : node - 1]
        rows[node] = sources
        for source in sources
            add_edge!(graph, source, node)
        end
    end
    network = Wflow.NetworkRiver(; graph, order = collect(1:n), upstream_nodes = rows)
    groups = Wflow.wave_batches(network)
    @test Wflow.river_front_start(groups, network, nothing) == 1
    plan = Wflow.river_batch_plan(network, nothing)
    if !isnothing(plan)
        domain = Wflow.DomainRiver(;
            network,
            parameters = Wflow.RiverParameters(;
                flow_width = fill(90.0, n), flow_length = fill(1000.0, n),
            ),
        )
        model = Wflow.RiverFlowModel(;
            routing_method = Wflow.KinematicWave(),
            timestepping = Wflow.TimeStepping(; use_halley = true),
            boundary_conditions = Wflow.RiverFlowBC(; n, reservoir = nothing),
            parameters = Wflow.RiverFlowParameters(;
                flow = Wflow.ManningFlowParameters(fill(0.03, n), fill(0.01, n), fill(91.0, n)),
                bankfull_depth = ones(n), bankfull_storage = fill(9.0e4, n),
            ),
            variables = Wflow.RiverFlowVariables(; n, q = fill(0.5, n), qlat = fill(0.001, n)),
            allocation = Wflow.NoAllocationRiverModel(n), floodplain = nothing,
        )
        Wflow.Libdl.dlopen(plan.path) do handle
            front = Wflow.Libdl.dlsym(handle, :wave_front; throw_error = false)
            chain = Wflow.Libdl.dlsym(handle, :wave_chain; throw_error = false)
            if !isnothing(front) && !isnothing(chain) && sizeof(Int) == 8
                for steps in (3, 24, 64), retry in (false, true)
                    a = deepcopy(model)
                    retry && (a.parameters.alpha[end] = 1.0e-53)
                    b = deepcopy(a)
                    Wflow.batch_river_chain!(a, domain, 300.0, steps, plan, chain, C_NULL)
                    reference = copy(plan.history)
                    fill!(plan.history, NaN)
                    @test Wflow.river_front!(b, domain, 300.0, steps, plan, 1, front) == !retry
                    if retry
                        @test b.variables.q == model.variables.q
                        Wflow.batch_river_chain!(b, domain, 300.0, steps, plan, chain, front)
                    end
                    @test isequal(reference, plan.history)
                    for field in (:q, :qin, :h, :storage, :q_cumulative, :qin_cumulative)
                        @test isequal(getfield(a.variables, field), getfield(b.variables, field))
                    end
                end
            end
        end
    end
end
