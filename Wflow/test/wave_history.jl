@testitem "unit: fixed-step wave history slot reuse" begin
    # Node 1 feeds both 3 and 4. Its slot must live until 4 has read it.
    network = Wflow.NetworkLand(;
        order = collect(1:6),
        upstream_nodes = [Int[], Int[], [1, 2], [1, 3], [4], Int[]],
    )
    groups = Wflow.wave_batches(network)
    slots, capacity = Wflow.chain_slots(network, groups)
    @test capacity == 2
    @test slots[1] != slots[2]
    @test slots[3] == slots[2]
    @test slots[4] in 1:capacity
    @test slots[5:6] == [0, 0]

    # All 33 headwaters remain live across a full batch and a tail.
    network = Wflow.NetworkLand(;
        order = collect(1:34),
        upstream_nodes = vcat([Int[] for _ in 1:33], [collect(1:33)]),
    )
    slots, capacity = Wflow.chain_slots(network, Wflow.wave_batches(network))
    @test capacity == 33
    @test sort(slots[1:33]) == collect(1:33)
    @test slots[end] == 0
end

@testitem "unit: storage-local routing respects upstream dependencies" begin
    # Two branches run against storage order. The shared outlet depends on both.
    network = Wflow.NetworkLand(;
        order = [6, 5, 3, 2, 4, 1],
        upstream_nodes = [Int[], [6], Int[], [3], [5, 2], [4]],
    )
    rows = Wflow.land_routing_rows(network)
    @test network.order[rows] == [3, 2, 6, 5, 4, 1]
    @test network.upstream_nodes[5] == [5, 2]
    @test_throws ErrorException Wflow.land_routing_rows(
        Wflow.NetworkLand(; order = [1, 2], upstream_nodes = [[2], Int[]]),
    )

    # A long chain and independent headwaters exercise backfilling across batches.
    sources = [i <= 40 && i > 1 ? [i - 1] : Int[] for i in 1:108]
    push!(sources, [40, 50, 108])
    network = Wflow.NetworkLand(; order = collect(1:109), upstream_nodes = sources)
    groups = Wflow.wave_batches(network)
    @test sort(reduce(vcat, groups)) == collect(1:109)
    @test all(group -> 1 <= length(group) <= 32, groups)
    batch = zeros(Int, length(sources))
    for (index, group) in enumerate(groups)
        batch[group] .= index
    end
    @test all(batch[u] < batch[v] for v in eachindex(sources) for u in sources[v])
end
