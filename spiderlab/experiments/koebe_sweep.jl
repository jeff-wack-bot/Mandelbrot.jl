# Koebe certificate (KoebeCertificate.jl) on spider results, checked against GroundTruth.
#   sweep:     every periodic angle with period ≤ 10, spider_solve in Float64
#   scaling:   families × period up to 64, spider_solve with BigFloat feet
#   iterates:  certify the plain spider iterate c_k (no Newton) at every step; first k that works
#   negative:  candidates that must not be certified for the given period
# Usage: julia --project=spiderlab spiderlab/experiments/koebe_sweep.jl [sweep|scaling|iterates|negative]
include(joinpath(@__DIR__, "..", "SpiderBench.jl")); using .SpiderBench
include(joinpath(@__DIR__, "..", "KoebeCertificate.jl")); using .KoebeCertificate
using Mandelbrot, Printf, Random
const M = Mandelbrot
const OUT = joinpath(@__DIR__, "..", "results")
what = isempty(ARGS) ? "sweep" : ARGS[1]
koebe_certify(M.spider_solve(1//7).c, 3)

# The cached references are 256-bit; certified bounds reach 1e-77, so polish the
# reference to 640 bits (Newton for f^p(0) = 0 from the 256-bit nucleus) before comparing.
const REF640 = Dict{Rational{BigInt},Complex{BigFloat}}()
ref640(θ, p) = get!(REF640, Rational{BigInt}(θ)) do
    p == 1 && return zero(Complex{BigFloat})
    c, ok = GroundTruth.nucleus(reference(θ).c, p; prec=640)
    ok || error("reference polish failed for $θ")
    c
end
function line(θ, p, c, tag)
    ref = (c = ref640(θ, p),)
    t = @elapsed k = koebe_certify(c, p)
    te = setprecision(() -> abs(Complex{BigFloat}(c) - ref.c), BigFloat, 640)
    sound = !k.ok || te <= k.err      # compared in BigFloat: the bound is tight to first order
    true_err = Float64(te)
    return (; θ, p, tag, ok=k.ok, reason=k.reason, err=Float64(k.err), inradius=Float64(k.inradius),
            w=Float64(k.w_upper), true_err, sound, time=t)
end
header = "angle,period,tag,ok,reason,err_bound,inradius,w_upper,true_err,sound,time"
row(x) = join([x.θ, x.p, x.tag, x.ok, "\"$(x.reason)\"", x.err, x.inradius, x.w, x.true_err, x.sound, x.time], ",")

if what == "sweep"
    open(joinpath(OUT, "koebe_sweep.csv"), "w") do io
        println(io, header)
        println(io, row(line(big(0)//1, 1, 0.0 + 0.0im, "main cardioid")))
        for p in 2:10, θ in periodic_angles(p)
            r = M.spider_solve(θ)
            x = line(θ, p, r.c, "spider_solve-f64")
            println(io, row(x))
        end
    end
elseif what == "scaling"
    open(joinpath(OUT, "koebe_scaling.csv"), "w") do io
        println(io, header)
        rng = MersenneTwister(1)
        for fam in (:cusp, :tip, :approx16, :approx14, :random, :doubling), p in [4, 8, 12, 16, 20, 24, 28, 32, 40, 48, 64]
            fam === :doubling && !ispow2(p) && continue
            θs = fam === :random ? [family(:random, p; rng=rng) for _ in 1:3] : [family(fam, p)]
            for θ in θs
                r = M.spider_solve(θ; feet=BigFloat)
                x = line(θ, p, r.c, "$fam-bigfeet")
                println(io, row(x)); flush(io)
                @printf("%-9s p=%2d ok=%-5s %-28s err=%.2e true=%.2e inr=%.2e t=%.3fs\n", fam, p, x.ok, x.reason, x.err, x.true_err, x.inradius, x.time)
            end
        end
    end
elseif what == "iterates"
    open(joinpath(OUT, "koebe_iterates.csv"), "w") do io
        println(io, "angle,period,first_certified_iterate,spider_solve_iterations,spider_solve_finish")
        for p in 2:12, θ in (p <= 8 ? periodic_angles(p) : [family(:cusp, p), family(:approx16, p), family(:tip, p)])
            S = M.standardspider(θ)
            first = 0
            for k in 1:3000
                S = M.spidermap(S)
                if koebe_certify(S.feet[2] / 2, p).ok
                    first = k; break
                end
            end
            r = M.spider_solve(θ)
            println(io, join([θ, p, first, r.iterations, r.finish], ","))
        end
    end
elseif what == "negative"
    open(joinpath(OUT, "koebe_negative.csv"), "w") do io
        println(io, "case,period,ok,reason")
        cases = [
            ("c=0 (period 1 center) as period 3", 0.0 + 0.0im, 3),
            ("c=-1 (period 2 center) as period 4", -1.0 + 0.0im, 4),
            ("c=i (Misiurewicz point) as period 3", 0.0 + 1.0im, 3),
            ("c=0.3+0.5i (outside M) as period 4", 0.3 + 0.5im, 4),
            ("c=1/4 (cusp) as period 1", 0.25 + 0.0im, 1),
            ("airplane center as period 6", M.spider_solve(3//7).c, 6),
            ("rabbit center + 0.05 as period 3", M.spider_solve(1//7).c + 0.05, 3),
        ]
        for (name, c, p) in cases
            k = koebe_certify(c, p)
            println(io, join(["\"$name\"", p, k.ok, "\"$(k.reason)\""], ","))
            println(rpad(name, 40), " ok=", k.ok, "  ", k.reason, k.ok ? "  err=$(Float64(k.err)) inr=$(Float64(k.inradius))" : "")
        end
    end
end
