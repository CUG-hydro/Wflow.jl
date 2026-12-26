# Historical comparison only. Run with the separate Moselle_Kernel_v9
# environment (Wflow 1.0.4), from the extracted experiment directory.
for file in (
        "init78", "build9", "vector9", "ssf9", "step9", "strict9", "reuse9",
        "route9", "combined9", "slim9",
    )
    Base.include(Main, abspath(file * ".jl"))
end

function compare_reference(events, model, multiplier, short_event)
    fast = Fast9(model, 1)
    bank = slim9!(Dict{Int, NTuple{18, Vector{Float64}}}(), events, fast.buf)
    combined = Combined9(fast, bank)
    run_windows(step) = vcat([testpath(ev, multiplier, 1.0, step).q for ev in events]...)
    testpath(short_event, multiplier, 1.0, fast)
    testpath(short_event, multiplier, 1.0, reference_step!)
    reference = run_windows(combined)
    run_windows(reference_step!)
    println("rep,mode,seconds,jit_s")
    for rep in 1:3
        order = isodd(rep) ? (reference_step!, combined) : (combined, reference_step!)
        for step in order
            GC.gc()
            result = @timed run_windows(step)
            @assert all(isfinite, result.value)
            if step === combined
                @assert isequal(result.value, reference)
            end
            label = step === combined ? "combined" : "native"
            println(join((rep, label, result.time, result.compile_time), ','))
            flush(stdout)
        end
    end
end

try
    compare_reference(es, m, k, warm)
finally
    W.close_files(m)
end
