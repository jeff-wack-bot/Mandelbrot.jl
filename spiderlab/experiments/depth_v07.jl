# v0.7.0 near the cusp, with the refinement depth of lift_leg at 12 (as released) and 40.
# Usage: julia --project=spiderlab spiderlab/experiments/depth_v07.jl
include(joinpath(@__DIR__, "..", "SpiderBench.jl")); using .SpiderBench
using Mandelbrot
src = read(joinpath(@__DIR__, "..", "Release07Spider.jl"), String)
include_string(Main, replace(src, "module Release07Spider" => "module R7Depth40", "depth = 12" => "depth = 40"))
for p in (8, 10, 12, 16, 20, 32), (name, m) in (("depth12", Release07Spider), ("depth40", R7Depth40))
    θ = Rational{Int}(family(:cusp, p)); ref = reference(θ)
    S = m.standardspider(θ); c = S.legs[2][1] / 2; it = 0
    t = @elapsed for k in 1:20000
        S = m.spidermap(S); cn = S.legs[2][1] / 2; it = k
        done = abs(cn - c) <= 8eps() * max(1, abs(cn)); c = cn; done && break
    end
    println("cusp p=$p $name iterations=$it err=$(Float64(abs(c - ref.c))) time=$(round(t; digits=2))s")
end
