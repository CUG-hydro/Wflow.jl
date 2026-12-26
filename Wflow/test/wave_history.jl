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
