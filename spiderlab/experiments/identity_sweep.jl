# Identity certificate (SpiderCertificate.jl): prove that the Koebe-certified center is the
# parameter c(θ) of the spider algorithm (HS Thm 7.7), not just some center of period p.
#   sweep:     every periodic angle with period ≤ 10 (Float64 spider_solve, BigFloat re-run if needed)
#   scaling:   families × period up to 64, spider_solve with BigFloat feet
#   iterates:  legs of the plain spider iterate S_k with the certified center; first k that works
#   negative:  spiders that are NOT the fixed point (T twisted by a Dehn twist about two feet,
#              wrong centers); none may be certified
# Usage: julia --project=spiderlab spiderlab/experiments/identity_sweep.jl [sweep|scaling|iterates|negative]
include(joinpath(@__DIR__, "..", "SpiderBench.jl")); using .SpiderBench
include(joinpath(@__DIR__, "..", "KoebeCertificate.jl")); using .KoebeCertificate
include(joinpath(@__DIR__, "..", "SpiderCertificate.jl")); using .SpiderCertificate
using Mandelbrot, Printf, Random
const M = Mandelbrot
const OUT = joinpath(@__DIR__, "..", "results")
what = isempty(ARGS) ? "sweep" : ARGS[1]

# Certify c(θ) = the Koebe-certified center: first with the legs of S (from spider_solve),
# then with the unpruned spider iterates σ^k(standard spider), k = 1..maxk (pruning can make
# legs cross, see the writeup). Returns (koebe, identity, time, k) with k = -1 for "legs of S".
function pipeline(θ, S, c, p; maxk=60, maxpoints=100_000)
    k = koebe_certify(Complex{BigFloat}(c), p)
    k.ok || return (k, nothing, 0.0, -1, "")
    t = @elapsed id = certify_identity(θ, S, k.c, k.err)
    first_reason = id.reason
    id.ok && return (k, id, t, -1, first_reason)
    T = M.standardspider(θ; feet=BigFloat)
    for j in 0:maxk
        t = @elapsed id = certify_identity(θ, T, k.c, k.err)
        id.ok && return (k, id, t, j, first_reason)
        sum(length, T.legs) > maxpoints && return (k, id, t, j, first_reason * " (unpruned spider too large)")
        j < maxk && (T = M.spidermap(T; prune=false))
    end
    return (k, id, t, maxk, first_reason)
end

function both(θ, S, c, p)
    k = koebe_certify(Complex{BigFloat}(c), p)
    k.ok || return (k, nothing, 0.0)
    t = @elapsed id = certify_identity(θ, S, k.c, k.err)
    return (k, id, t)
end
header = "angle,period,tag,koebe_ok,identity_ok,reason,first_reason,unpruned_steps,refinements,time"
function prow(θ, p, tag, k, id, t, steps, first_reason)
    reason = id === nothing ? "koebe: " * k.reason : id.reason
    join([θ, p, tag, k.ok, id !== nothing && id.ok, "\"$reason\"", "\"$first_reason\"", steps,
          id === nothing ? 0 : id.refinements, t], ",")
end
function row(θ, p, tag, S, k, id, t)
    reason = id === nothing ? "koebe: " * k.reason : id.reason
    join([θ, p, tag, k.ok, id !== nothing && id.ok, "\"$reason\"",
          "\"$(id === nothing ? "" : join(id.twists, ' '))\"", id === nothing ? 0 : id.refinements,
          sum(length, S.legs), t], ",")
end

# Dehn twist about a circle around feet a and b (and no other foot), applied to every leg.
# Legs are densified first so that the image polylines stay disjoint.
function dehn_twist(S::M.Spider, a::Int, b::Int; turns=1)
    F = ComplexF64.(S.feet)
    m = (F[a] + F[b]) / 2
    r1 = 0.6 * abs(F[a] - F[b])
    others = [abs(F[k] - m) for k in eachindex(F) if k != a && k != b]
    r2 = 0.9 * minimum(others; init=Inf)
    r2 > 1.2r1 || return nothing
    h(z) = (d = abs(z - m); d <= r1 ? z : d >= r2 ? z : m + (z - m) * cispi(2turns * (r2 - d) / (r2 - r1)))
    legs = map(S.legs) do L
        out = ComplexF64[L[1]]
        for i in 1:(length(L)-1)
            p, q = ComplexF64(L[i]), ComplexF64(L[i+1])
            # parameters where |p + t(q-p) - m| ≤ r2: insert 600 points there
            d = q - p; A = abs2(d); B = real(conj(p - m) * d); C = abs2(p - m) - r2^2
            disc = B^2 - A * C
            if A > 0 && disc > 0
                t1 = clamp((-B - sqrt(disc)) / A, 0, 1); t2 = clamp((-B + sqrt(disc)) / A, 0, 1)
                for t in range(t1, t2; length=600)
                    0 < t < 1 && push!(out, h(p + t * d))
                end
            end
            push!(out, h(q))
        end
        out[end] = L[end]
        out
    end
    return M.Spider{BigFloat,Float64}(S.angle, S.orbit, S.kneading_sequence, legs, Complex{BigFloat}.(S.feet))
end

if what == "sweep"
    open(joinpath(OUT, "identity_sweep.csv"), "w") do io
        println(io, header)
        for p in 2:10, θ in periodic_angles(p)
            r = M.spider_solve(θ; feet=BigFloat)
            k, id, t, steps, fr = pipeline(θ, r.spider, r.c, p)
            println(io, prow(θ, p, "bigfeet", k, id, t, steps, fr)); flush(io)
            (id === nothing || !id.ok) && println("FAIL ", θ, " ", id === nothing ? k.reason : id.reason)
        end
    end
elseif what == "scaling"
    open(joinpath(OUT, "identity_scaling.csv"), "w") do io
        println(io, header)
        rng = MersenneTwister(1)
        for fam in (:cusp, :tip, :approx16, :approx14, :random, :doubling), p in [4, 8, 12, 16, 20, 24, 28, 32, 40, 48, 64]
            fam === :doubling && !ispow2(p) && continue
            θs = fam === :random ? [family(:random, p; rng=rng) for _ in 1:3] : [family(fam, p)]
            for θ in θs
                r = M.spider_solve(θ; feet=BigFloat)
                k, id, t, steps, fr = pipeline(θ, r.spider, r.c, p; maxk=30)
                println(io, prow(θ, p, "$fam-bigfeet", k, id, t, steps, fr)); flush(io)
                @printf("%-9s p=%2d koebe=%-5s id=%-5s steps=%3d %-40s t=%.3fs\n", fam, p, k.ok, id !== nothing && id.ok,
                        steps, id === nothing ? k.reason : id.reason, t)
            end
        end
    end
elseif what == "iterates"
    open(joinpath(OUT, "identity_iterates.csv"), "w") do io
        println(io, "angle,period,first_iterate_pruned,first_iterate_unpruned,spider_solve_iterations")
        for p in 2:12, θ in (p <= 7 ? periodic_angles(p) : [family(:cusp, p), family(:approx16, p), family(:tip, p)])
            r = M.spider_solve(θ; feet=BigFloat)
            k = koebe_certify(Complex{BigFloat}(r.c), p)
            firsts = map((true, false)) do prune
                S = M.standardspider(θ; feet=BigFloat)
                for j in 0:200
                    certify_identity(θ, S, k.c, k.err).ok && return j
                    S = M.spidermap(S; prune=prune)
                end
                return -1
            end
            println(io, join(string.(Any[θ, p, firsts..., r.iterations]), ","))
            println(θ, " p=", p, " first (pruned, unpruned) = ", firsts)
        end
    end
elseif what == "negative"
    open(joinpath(OUT, "identity_negative.csv"), "w") do io
        println(io, "case,angle,period,identity_ok,reason")
        n_twist = 0; n_bad = 0; n_base = 0
        for p in 3:7, θ in periodic_angles(p)
            r = M.spider_solve(θ; feet=BigFloat)
            k, id0, _, steps, _ = pipeline(θ, r.spider, r.c, p)
            (id0 === nothing || !id0.ok) && continue
            # the certified spider, with its feet moved to the (Float64) orbit of the center
            T0 = steps < 0 ? r.spider : foldl((S, _) -> M.spidermap(S; prune=false), 1:steps; init=M.standardspider(θ; feet=BigFloat))
            Zc = let c = ComplexF64(k.c), w = c, Z = ComplexF64[]
                for _ in 1:p; push!(Z, 2 * (w / c - 1)); w = w^2 + c; end
                Z[1] = 0; Z[p] = -2; Z
            end
            T0 = M.Spider{BigFloat,Float64}(T0.angle, T0.orbit, T0.kneading_sequence,
                                            [vcat(L[1:end-1], [Zc[i]]) for (i, L) in enumerate(T0.legs)], Complex{BigFloat}.(Zc))
            certify_identity(θ, T0, k.c, k.err).ok || continue
            n_base += 1
            for a in 1:p, b in (a+1):p, turns in (1, -1)
                T = dehn_twist(T0, a, b; turns=turns)
                T === nothing && continue
                id = certify_identity(θ, T, k.c, k.err)
                n_twist += 1; n_bad += id.ok
                println(io, join(["\"Dehn twist$(turns > 0 ? "" : "^-1") about feet $a,$b\"", θ, p, id.ok, "\"$(id.reason)\""], ","))
            end
            # control: the identity map (turns = 0) through the same densification must still certify
            T = dehn_twist(T0, 1, 2; turns=0)
            T !== nothing && println(io, join(["\"control: zero twist about feet 1,2\"", θ, p,
                                              certify_identity(θ, T, k.c, k.err).ok, "\"(must be true)\""], ","))
            flush(io)
        end
        println("base spiders: $n_base, twisted spiders: $n_twist, certified (must be 0): $n_bad")
        # wrong centers: the certified spider of θ with the center of another component of the same period
        for (θ, θw) in [(1//7, 3//7), (1//7, 6//7), (1//15, 3//15), (1//15, 7//15), (3//31, 5//31), (1//31, 15//31)]
            r = M.spider_solve(θ; feet=BigFloat); p = length(r.spider.legs)
            rw = M.spider_solve(θw; feet=BigFloat)
            k = koebe_certify(Complex{BigFloat}(rw.c), p)
            for steps in (-1, 0, 5, 20)
                T = steps < 0 ? r.spider : foldl((S, _) -> M.spidermap(S; prune=false), 1:steps; init=M.standardspider(θ; feet=BigFloat))
                id = certify_identity(θ, T, k.c, k.err)
                println(io, join(["\"center of $θw, legs of θ-spider ($(steps < 0 ? "spider_solve" : "σ^$steps"))\"", θ, p, id.ok, "\"$(id.reason)\""], ","))
                println("center of $θw for $θ (steps=$steps): ", id.ok, "  ", id.reason)
            end
        end
        # a spider whose legs cross (pruned spider iteration for 35/93) must fail validity
        let θ = 35//93, r = M.spider_solve(θ; feet=BigFloat), k = koebe_certify(Complex{BigFloat}(r.c), 10)
            S = foldl((S, _) -> M.spidermap(S), 1:200; init=r.spider)
            id = certify_identity(θ, S, k.c, k.err)
            println(io, join(["\"pruned spider with crossing legs\"", θ, 10, id.ok, "\"$(id.reason)\""], ","))
            println("pruned 35/93: ", id.ok, " ", id.reason)
        end
        # the same center for both angles landing at its root (positive control)
        for (θ, θ2) in [(1//7, 2//7), (1//15, 2//15), (3//15, 4//15), (1//3, 2//3)]
            r = M.spider_solve(θ; feet=BigFloat); r2 = M.spider_solve(θ2; feet=BigFloat)
            k, id, _, _, _ = pipeline(θ2, r2.spider, r.c, length(r.spider.legs))
            println(io, join(["\"center of $θ with spider of $θ2 (same root: must certify)\"", θ2, length(r.spider.legs), id.ok, "\"$(id.reason)\""], ","))
            println("center of $θ for $θ2: ", id.ok, "  ", id.reason)
        end
    end
end
