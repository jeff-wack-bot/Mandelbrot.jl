# Per-step correctness of the lifting in v0.7.0 (Release07Spider), as in lift_correctness.jl:
# every step is compared with one step of the unrefined, unpruned shoulder-first map applied
# to the same spider with densified legs. v0.7.0 stores legs foot -> shoulder; they are
# reversed for the comparison.
#
# Usage: julia --project=spiderlab spiderlab/experiments/lift_correctness_v07.jl [steps]
include(joinpath(@__DIR__, "..", "SpiderBench.jl")); using .SpiderBench
using Mandelbrot
const M = Mandelbrot; const U = UpgradeSpider; const R7 = Release07Spider
steps = isempty(ARGS) ? 30 : parse(Int, ARGS[1])

function dense(P)
    out = [P[1]]
    function rec(a, b)
        if abs(b - a) > 1e-3 * min(abs(a), abs(b)) + 1e-9
            m = (a + b) / 2; rec(a, m); rec(m, b)
        else
            push!(out, b)
        end
    end
    for k in 1:length(P)-1; rec(P[k], P[k+1]); end
    return out
end
# v0.7.0 lets foot 1 drift from 0 by rounding (2(u-1) with u = 1 - eps); the critical
# foot is pinned to -2 regardless. Pin foot 1 to 0 as well, otherwise the reference
# propagates the drift into the critical foot (-2 + 1e-8) and every step "fails".
function shoulderfirst(S7)
    L = [reverse(leg) for leg in S7.legs]
    L[1][end] = 0
    return L
end
feet(S7) = (F = [leg[1] for leg in S7.legs]; F[1] = 0; F)
reference_step(S7) = U.spidermap(U.Spider{Float64,Float64}(S7.angle, S7.orbit, S7.kneading_sequence,
                                 [dense(P) for P in shoulderfirst(S7)], feet(S7)); refine=false, prune=false)
function wronglegs(S7, R)
    bad = 0
    L = shoulderfirst(S7); F = feet(S7)
    for i in eachindex(F)
        w = M.leg_windings(L[i], R.legs[i], F, i)
        (w === nothing || !allequal([w[j] for j in eachindex(w) if j != i])) && (bad += 1)
    end
    return bad
end

angles = vcat([periodic_angles(p) for p in 2:8]..., preperiodic_angles(32))
out = open(joinpath(@__DIR__, "..", "results", "lift_correctness_v07.csv"), "w")
println(out, "impl,angle,steps,bad_steps,bad_legs,feet_mismatch,first_bad")
for θ in angles
    S = R7.standardspider(Rational{Int}(θ))
    badsteps = 0; badlegs = 0; feetbad = 0; first = 0
    for it in 1:steps
        R = reference_step(S)
        S = R7.spidermap(S)
        F = feet(S)
        fm = maximum(abs.(F .- R.feet)) > 1e-8 * max(1, maximum(abs, R.feet))
        b = fm ? 0 : wronglegs(S, R)
        if fm || b > 0
            badsteps += 1; badlegs += b; feetbad += fm; first == 0 && (first = it)
        end
    end
    println(out, join(["v0.7.0", θ, steps, badsteps, badlegs, feetbad, first], ","))
    flush(out)
end
close(out)
println("done")
