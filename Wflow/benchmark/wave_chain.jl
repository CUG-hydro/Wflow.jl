# Compare two compiled wave_batch.c libraries, including tails and fallback masks.
using Libdl
using Random

function check_kernel(old, new)
    rng = Xoshiro(42)
    before = zeros(32, 136)
    after = similar(before)
    for _ in 1:10000
        n = rand(rng, 1:32)
        steps = rand(rng, 2:64)
        fill!(before, 0.0)
        wet = rand(rng)
        for i in 1:n
            before[i, 4] = 10 + 100 * rand(rng)
            before[i, 5] = 1000 + 1000 * rand(rng)
            rand(rng) < wet || continue
            q = 0.0002 * rand(rng)
            before[i, 2] = q
            before[i, 3] = (rand(rng) < 0.1 ? -2 : 1) * 1e-8 * rand(rng)
            before[i, 6] = q^0.2
            for k in 1:steps
                before[i, 8 + k] = rand(rng) * 0.001
            end
            rand(rng) < 0.1 && (before[i, 8 + rand(rng, 1:steps)] = -1)
        end
        copyto!(after, before)
        a = solve!(old, before, n, steps)
        b = solve!(new, after, n, steps)
        @assert a == b && reinterpret(UInt64, before) == reinterpret(UInt64, after)
    end
    println("10,000 chains matched exactly")
    for wet in (false, true)
        fill!(before, 0.0)
        before[:, 4] .= 20.0
        before[:, 5] .= 1000.0
        wet && (before[:, 3] .= 1e-8)
        for kernel in (old, new)
            solve!(kernel, before, 32, 12)
            seconds = @elapsed for _ in 1:10000
                solve!(kernel, before, 32, 12)
            end
            println("wet=$wet ns/cell/substep=", seconds * 1e9 / (10000 * 32 * 12))
        end
    end
end

function solve!(kernel, data, n, steps)
    return ccall(
        kernel, UInt32, (Ptr{Cdouble}, Cint, Cdouble, Cint), data, n, 7200.0, steps,
    )
end

function checked_kernel(handle)
    @assert ccall(dlsym(handle, :wave_batch_supported), Cint, ()) != 0
    return dlsym(handle, :wave_chain)
end

dlopen(ARGS[1]) do old
    dlopen(ARGS[2]) do new
        check_kernel(checked_kernel(old), checked_kernel(new))
    end
end
