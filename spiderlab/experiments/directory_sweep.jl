# Sweeps for the directory (src/directory.jl): locate and identify at scale.
#   julia --project=spiderlab spiderlab/experiments/directory_sweep.jl MODE [ARGS]
# Writes one CSV line per case to stdout (flushed), so partial results survive.
using Mandelbrot, Random, Printf
const M = Mandelbrot
mode = ARGS[1]
out(xs...) = (println(join(xs, ",")); flush(stdout))
periodic(p) = [k // (2^p - 1) for k in 0:(2^p - 2) if M.period(k // (2^p - 1)) == p]

if mode == "periodic"            # ARGS[2] = period: locate every angle, compare with the Float64 spider
    p = parse(Int, ARGS[2])
    for θ in periodic(p)
        t = @elapsed L = locate(θ; digits = 30)
        ref = p == 1 ? 0.0im : parameter(θ, 2000)     # (the Float64 spider fails for θ = 0)
        out(θ, L.kind, L.certified, L.identity, Float64(L.radius), @sprintf("%.3e", abs(ComplexF64(L.c) - ref)), round(t, digits = 3))
    end
elseif mode == "preperiodic"     # ARGS[2], ARGS[3] = range of denominators (even)
    for d in parse(Int, ARGS[2]):parse(Int, ARGS[3]), a in 1:(d - 1)
        (iseven(d) && gcd(a, d) == 1) || continue
        θ = a // d
        t = @elapsed L = locate(θ; digits = 30)
        ref = parameter(θ, 2000)
        out(θ, L.kind, L.certified, L.identity, Float64(L.radius), @sprintf("%.3e", abs(ComplexF64(L.c) - ref)), round(t, digits = 3))
    end
elseif mode == "deep"            # random periodic angles of large period, and preperiodic ones
    rng = MersenneTwister(1)
    for p in (16, 24, 32, 48, 64, 96, 128, 192, 256), j in 1:3
        θ = Rational{BigInt}(rand(rng, big(1):(big(2)^p - 2)) // (big(2)^p - 1))
        M.angletype(θ)[2] == p || continue
        t = @elapsed L = locate(θ; digits = 30)
        out("p=$p", θ, L.kind, L.certified, L.identity, Float64(L.radius), round(t, digits = 2))
    end
    for (l, k) in ((3, 5), (6, 10), (12, 20), (24, 40)), j in 1:3
        num = rand(rng, big(1):(big(2)^(l + k) - 1))
        θ = Rational{BigInt}(num // ((big(2)^k - 1) * big(2)^l))
        M.angletype(θ) == (l, k) || continue
        t = @elapsed L = locate(θ; digits = 30)
        out("l=$l k=$k", θ, L.kind, L.certified, L.identity, Float64(L.radius), round(t, digits = 2))
    end
elseif mode == "roundtrip"       # ARGS[2] = max period: interior points and roots of every component
    pmax = parse(Int, ARGS[2])
    rng = MersenneTwister(2)
    for p in 1:pmax, θ in periodic(p)
        A = AngledInternalAddress(θ)
        p == 1 || θ == minimum(Rational.(criticalanglesof(A))) || continue   # one angle per component
        ρ = 0.7 * cispi(2 * rand(rng))
        L = locate(A, ρ; digits = 20, check = false)
        I = identify(ComplexF64(L.c))
        okI = I.kind == :interior && I.address !== nothing && I.address.addr == A.addr && I.address.angles == A.angles
        R = root(A; digits = 20, check = false)
        J = identify(ComplexF64(R.c))
        okR = J.kind in (:boundary, :exterior, :interior)
        out(θ, "interior", I.kind, okI, I.certified, "root", J.kind, okR)
    end
elseif mode == "misiurewicz"     # identify(locate(θ).c) gives back θ
    for d in parse(Int, ARGS[2]):parse(Int, ARGS[3]), a in 1:(d - 1)
        (iseven(d) && gcd(a, d) == 1) || continue
        θ = a // d
        L = locate(θ; digits = 30, check = false)
        t = @elapsed I = identify(L.c)
        near = I.location isa Identification ? I.location : nothing
        found = θ in I.angles || (near !== nothing && θ in near.angles)
        out(θ, I.kind, I.certified, found, near === nothing ? "" : near.kind, round(t, digits = 2))
    end
elseif mode == "grid"            # ARGS[2]: rows of a 61 × 31 grid on [-2, 0.5] × [0, 1.25]
    rows = eval(Meta.parse(ARGS[2]))
    for j in rows, i in 0:60
        c = complex(-2 + 2.5i / 60, 1.25j / 30)
        t = @elapsed I = identify(c)
        a = I.address === nothing ? "" : replace(split(sprint(show, I.address), '\n')[end], "," => ";")
        out(real(c), imag(c), I.kind, I.certified, I.period, length(a) > 40 ? first(a, 40) * "…" : a, round(t, digits = 2))
    end
end
