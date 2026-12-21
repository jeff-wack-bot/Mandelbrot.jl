# Current src/spidermap.jl vs the implementation released in v0.7.0 (Release07Spider):
# (1) exhaustive sweep, (2) scaling families, (3) steady-state timings.
# Usage: julia --project=spiderlab spiderlab/experiments/compare_v07.jl [sweep|scaling|timing]
include(joinpath(@__DIR__, "..", "SpiderBench.jl")); using .SpiderBench
using Mandelbrot
using Random, Printf
const OUT = joinpath(@__DIR__, "..", "results")
what = isempty(ARGS) ? "sweep" : ARGS[1]
run_v07(1//7); run_v07(1//6); run_new(1//7); run_new(1//6); run_new(1//7; feet=BigFloat)

current(θ; kw...) = [run_new(θ; impl="current", kw...), run_new(θ; impl="current-nopolish", polish=false, kw...)]

if what == "sweep"
    angles = vcat([periodic_angles(p) for p in 2:10]..., preperiodic_angles(64))
    rows = Row[]; t0 = time()
    for (k, θ) in enumerate(angles)
        reference(θ)
        push!(rows, run_v07(θ))
        append!(rows, current(θ))
        k % 200 == 0 && (println("$k / $(length(angles))  $(round(time()-t0))s"); flush(stdout))
    end
    write_csv(joinpath(OUT, "compare_v07_sweep.csv"), rows)
elseif what == "scaling"
    rows = Row[]; rng = MersenneTwister(1)
    for fam in (:cusp, :tip, :approx16, :approx14, :random, :doubling), p in [4, 6, 8, 10, 12, 16, 20, 24, 28, 32, 40, 48, 64]
        fam === :doubling && !ispow2(p) && continue
        θs = fam === :random ? [family(:random, p; rng=rng) for _ in 1:5] : [family(fam, p)]
        for θ in θs
            reference(θ)
            batch = [run_v07(θ); run_new(θ; impl="current-f64"); run_new(θ; impl="current-bigfeet", feet=BigFloat)]
            for r in batch; r.note = "$fam " * r.note; end
            append!(rows, batch)
            println(fam, " ", p, " ", join(["$(x.impl):$(x.status)/$(x.iterations)" for x in batch], "  ")); flush(stdout)
        end
    end
    write_csv(joinpath(OUT, "compare_v07_scaling.csv"), rows)
elseif what == "timing"
    open(joinpath(OUT, "compare_v07_timing.csv"), "w") do out
        println(out, "family,period,impl,status,iterations,min_time,bytes,points")
        for fam in (:cusp, :tip, :approx16, :approx14, :doubling), p in (8, 16, 32)
            fam === :doubling && !ispow2(p) && continue
            θ = family(fam, p)
            for (name, f) in (("v0.7.0", () -> run_v07(θ)), ("current-f64", () -> run_new(θ; impl="current-f64")),
                              ("current-bigfeet", () -> run_new(θ; impl="current-bigfeet", feet=BigFloat)))
                rs = [f() for _ in 1:3]
                r = rs[argmin([x.time for x in rs])]
                println(out, join([fam, p, name, r.status, r.iterations, r.time, r.bytes, r.points], ","))
                @printf("%-9s p=%2d %-16s %-12s it=%4d  %.4f s  %8.2f MB  pts=%d\n", fam, p, name, r.status, r.iterations, r.time, r.bytes/2^20, r.points)
                flush(stdout)
            end
        end
    end
end
