# From a parameter c to its angled internal address: the reverse of what Mandelbrot.jl
# does (angled internal address -> angle -> spider -> parameter).
#
#   1. exterior: ball arithmetic finds n with |f_c^n(0)| > max(2, |c|), so c ∉ M (proof).
#   2. interior: find an attracting cycle of f_c numerically, then certify it with the
#      Koebe certificate (trapping box around the cycle). This proves that c lies in a
#      hyperbolic component W of exact period p, so c ∈ M (proof).
#   3. center: follow the internal ray of W from c to its center c₀. A chain of Koebe disks
#      D(c_k, R_k) ⊂ W with c_{k+1} ∈ D(c_k, R_k) proves that every c_k is in W. A final
#      Koebe certificate at (a Newton approximation of) c₀ bounds the distance E to the
#      true center (proof).
#   4. angle: trace parameter rays outwards from points near the root of W, reading off the
#      binary digits of their angles; the first p digits of a ray landing near the root give
#      a candidate angle θ = (digits)/(2^p - 1) (heuristic: wrong guesses are rejected in 5).
#   5. identity: run the spider algorithm for θ and certify (SpiderCertificate) that c(θ) is
#      the center found in 3 (proof). Then the angled internal address of W is computed
#      exactly from θ by Mandelbrot.AngledInternalAddress.
# When a step cannot be done, the result says how far it got; nothing unproved is claimed.
module ParameterAddress

using Arblib
using Mandelbrot
const M = Mandelbrot

include("KoebeCertificate.jl")
using .KoebeCertificate
using .KoebeCertificate: ubound, lbound
include("SpiderCertificate.jl")
using .SpiderCertificate

export parameter_address, AddressResult, escape_certificate, find_attracting_cycle,
       exray_out, chain_to_center, root_angle_candidates, each_root_angle

"""
Result of [`parameter_address`](@ref).

- `status`: `:exterior` (proved c ∉ M), `:interior` (proved: c is in a hyperbolic component
  of period `period`, so c ∈ M) or `:undecided`.
- `address`: the angled internal address of the component, or `nothing`.
- `certified`: whether the address is proved (identity certificate) or only a guess.
- `angle`: a root angle of the component (exact rational), `center` and `center_err`:
  the center of the component lies within `center_err` of `center`.
- `escape_time`: for `:exterior`, the certified escape time.
- `chain`: number of Koebe disks from c to the center.
"""
struct AddressResult
    status::Symbol
    address::Union{Nothing,AngledInternalAddress}
    certified::Bool
    period::Int
    angle::Union{Nothing,Rational{BigInt}}
    center::Union{Nothing,Complex{BigFloat}}
    center_err::BigFloat
    escape_time::Int
    chain::Int
    reason::String
end
AddressResult(status, reason; period=0, escape_time=0, chain=0, center=nothing, center_err=big(Inf),
              address=nothing, certified=false, angle=nothing) =
    AddressResult(status, address, certified, period, angle, center, center_err, escape_time, chain, reason)

function Base.show(io::IO, r::AddressResult)
    print(io, "AddressResult(:", r.status)
    r.period > 0 && print(io, ", period ", r.period)
    r.address !== nothing && print(io, ", ", join(addressparts(r.address), " "), r.certified ? " (certified)" : " (NOT certified)")
    r.angle !== nothing && print(io, ", θ = ", r.angle)
    r.escape_time > 0 && print(io, ", escapes at n = ", r.escape_time)
    print(io, ", \"", r.reason, "\")")
end
addressparts(a::AngledInternalAddress) =
    [i < length(a.addr) ? "$(a.addr[i]) —$(a.angles[i])→" : "$(a.addr[i])" for i in eachindex(a.addr)]

toacb(c::Complex, prec) = Acb(Arb(BigFloat(real(c); precision=prec); prec=prec),
                              Arb(BigFloat(imag(c); precision=prec); prec=prec); prec=prec)

"""
    escape_certificate(c; maxiter=10^5, prec=128)

Return n > 0 if ball arithmetic proves |f_c^n(0)| > max(2, |c|) (then c ∉ M), else 0.
"""
function escape_certificate(c::Complex; maxiter::Int=100_000, prec::Int=128)
    cb = toacb(c, prec)
    R = max(big(2), ubound(cb))
    z = zero(cb)
    for n in 1:maxiter
        z = z^2 + cb
        lbound(z) > R && return n
        ubound(z) - lbound(z) > 4 && return 0   # the ball blew up: undecided at this precision
    end
    return 0
end

iterate_f(z, c, n) = (for _ in 1:n; z = z^2 + c; end; z)

# f^n and its derivatives in z and c at the point z (plain numbers; see KoebeCertificate.jets)
function jets(z, c, n)
    F = z; Fz = one(z); Fzz = zero(z); Fc = zero(z); Fzc = zero(z)
    for _ in 1:n
        Fzz = 2 * Fz^2 + 2 * F * Fzz
        Fzc = 2 * Fz * Fc + 2 * F * Fzc
        Fz = 2 * F * Fz
        Fc = 2 * F * Fc + 1
        F = F^2 + c
    end
    return (; F, Fz, Fzz, Fc, Fzc)
end

"""
    find_attracting_cycle(c; pmax=1000, maxiter=10^6)

Heuristic search for the attracting cycle of f_c: iterate the critical orbit, then try
Newton's method for f^p(z) = z for p = 1, 2, ... from the current orbit point. Returns
`(p, z, ρ)` (period, a point of the cycle, multiplier) or `nothing`. Since f_c has at most
one attracting cycle, the first p for which Newton finds a fixed point of f^p with |ρ| < 1
is its exact period (checked rigorously later).
"""
function find_attracting_cycle(c::Complex; pmax::Int=1000, maxiter::Int=1_000_000)
    z = zero(c)
    done = 0
    T = real(typeof(c))
    tol = 64 * eps(T)
    for N in (100, 1_000, 10_000, 100_000, 1_000_000)
        N > maxiter && break
        for _ in done+1:N
            z = z^2 + c
            abs2(z) > 4 && return nothing
        end
        done = N
        for p in 1:pmax
            w = z
            ok = false
            for _ in 1:40
                J = jets(w, c, p)
                dw = (J.F - w) / (J.Fz - 1)
                isfinite(dw) || break
                w -= dw
                if abs(dw) <= tol * (1 + abs(w)) * max(1, abs(J.Fz))
                    ok = true
                    break
                end
            end
            ok || continue
            ρ = jets(w, c, p).Fz
            if abs(ρ) < 1 && abs(w - z) < 0.5
                # Newton for f^d can miss its tolerance through rounding, which makes the search
                # skip to a multiple of the period: reduce to the smallest d | p with f^d(w) ≈ w.
                for d in 1:p
                    p % d == 0 || continue
                    abs(iterate_f(w, c, d) - w) <= sqrt(eps(T)) * (1 + abs(w)) || continue
                    return (d, w, jets(w, c, d).Fz)
                end
            end
        end
    end
    return nothing
end

"""
    interior_newton(z, c, p, ρ; maxit=60)

Newton's method in (z, c) for f_c^p(z) = z, (f_c^p)'(z) = ρ. Returns (z, c, converged).
"""
function interior_newton(z, c, p, ρ; maxit::Int=60)
    tol = 64 * eps(real(typeof(c)))
    for _ in 1:maxit
        J = jets(z, c, p)
        G1 = J.F - z; G2 = J.Fz - ρ
        a11 = J.Fz - 1; a12 = J.Fc; a21 = J.Fzz; a22 = J.Fzc
        det = a11 * a22 - a12 * a21
        dz = (G1 * a22 - a12 * G2) / det
        dc = (a11 * G2 - a21 * G1) / det
        (isfinite(dz) && isfinite(dc)) || return (z, c, false)
        z -= dz; c -= dc
        abs(dz) + abs(dc) <= tol * (1 + abs(z) + abs(c)) && return (z, c, true)
    end
    return (z, c, false)
end

# Newton's method for f_c^p(z) = z with c fixed, in the precision of c (the cycle point from
# find_attracting_cycle may be only Float64-accurate; near ∂W the trapping disk is tiny)
function polish_cycle(z, c, p; maxit::Int=50)
    z = convert(typeof(c), z)
    tol = 64 * eps(real(typeof(c)))
    for _ in 1:maxit
        J = jets(z, c, p)
        dz = (J.F - z) / (J.Fz - 1)
        isfinite(dz) || break
        z -= dz
        abs(dz) <= tol * (1 + abs(z)) && break
    end
    return z
end

# Newton's method for the nucleus, f_c^p(0) = 0
function nucleus_newton(c, p; maxit::Int=100)
    tol = 64 * eps(real(typeof(c)))
    for _ in 1:maxit
        z = zero(c); dz = zero(c)
        for _ in 1:p
            dz = 2 * z * dz + 1
            z = z^2 + c
        end
        d = z / dz
        isfinite(d) || return (c, false)
        c -= d
        abs(d) <= tol * (1 + abs(c)) && return (c, true)
    end
    return (c, false)
end

"""
    chain_to_center(c, z, ρ, p; prec)

Follow the internal ray of the component W ∋ c from c (with cycle point z and multiplier ρ)
to the center of W, certifying a chain of Koebe disks. Returns
`(ok, reason, koebe_at_center, chain_length)`; when `ok`, the center of the component that
contains c lies within `koebe_at_center.err` of `koebe_at_center.c`.
"""
function chain_to_center(c, z, ρ, p; prec::Int)
    setprecision(BigFloat, prec) do
        ck = Complex{BigFloat}(c); zk = Complex{BigFloat}(z)
        ρ0 = Complex{BigFloat}(ρ)
        zk = polish_cycle(zk, ck, p)
        ρ0 = jets(zk, ck, p).Fz     # recompute in full precision: near ∂W, 1 - |ρ| can be ~ eps
        k = koebe_certify(ck, p; prec=prec, center=zk)
        k.ok || return (false, "Koebe certificate at c failed: $(k.reason)", k, 0)
        # first step in t: the Koebe radius is ≈ (1 - |ρ|²)/(4|ρ'|) and a step h in t moves ρ by
        # h|ρ₀|, i.e. c by about h|ρ₀|/|ρ'|; so start with h ≈ (1 - |ρ|²)/(8|ρ₀|) (then double)
        t = big(1.0); n = 1
        h = min(big(1.0), max((1 - k.w_upper^2) / (8 * abs(ρ0)), big(2.0)^(-prec + 16)))
        while true
            # stop at |ρ| ≤ 1/16: then |c_k - c₀| ≈ |ρ|/|ρ'| is well inside the Koebe radius
            # (1 - |ρ|²)/(4|ρ'|) (at |ρ| = 1/4 the two are about equal)
            if t * abs(ρ0) <= 1 // 16
                c0, ok = nucleus_newton(ck, p)
                ok || return (false, "Newton's method for the nucleus failed", k, n)
                inside = ubound(toacb(c0, prec) - toacb(ck, prec)) < k.inradius
                inside || return (false, "nucleus not inside the last Koebe disk", k, n)
                k0 = koebe_certify(c0, p; prec=prec)
                k0.ok || return (false, "Koebe certificate at the nucleus failed: $(k0.reason)", k0, n)
                return (true, "certified chain", k0, n + 1)
            end
            success = false
            for _ in 1:80
                tn = max(t - h, big(0))
                zn, cn, ok = interior_newton(zk, ck, p, tn * ρ0)
                if ok && ubound(toacb(cn, prec) - toacb(ck, prec)) < k.inradius
                    kn = koebe_certify(cn, p; prec=prec, center=zn)
                    if kn.ok
                        ck, zk, k, t = cn, zn, kn, tn
                        n += 1
                        success = true
                        h *= 2
                        break
                    end
                end
                h /= 2
            end
            success || return (false, "internal ray: no admissible step at t = $(Float64(t))", k, n)
        end
    end
end

"""
    exray_out(c; sharpness=8, er=256, newton=2)

Trace the parameter ray through the exterior point c outwards and return the binary
digits b_1 b_2 ... b_N of its angle θ, N = the escape time of c (or `nothing` if c does not
escape within `maxiter`). Works in the precision of c.

Along the ray, z_n = f_c^{n-1}(c) satisfies Φ_c(z_n) = Φ_M(c)^{2^{n-1}}, so for large |z_n|
the angle of z_n (in turns) is x_n ≈ 2^{n-1}θ mod 1 = 0.b_n b_{n+1}…. At level n we move c
so that z_n = r e^{2πi x_n} for radii r growing from er to er² (Newton's method on log z_n,
which is close to linear in c), then drop to level n - 1: of the two angles (x_n + b)/2,
b ∈ {0, 1}, with doubling x_n, take the one closer to the angle of z_{n-1}. Fixing the target
angle from the digits read so far keeps errors from accumulating along the ray (the scheme
of C. Heiland-Allen's mandelbrot-numerics, m_d_exray_out).
"""
function exray_out(c::Complex{T}; sharpness::Int=8, er=256.0, newton::Int=2,
                   maxiter::Int=100_000) where {T<:AbstractFloat}
    erb = T(er)
    # escape time: n with z_1 = c, z_2, ..., |z_n| > er first
    z = c; n = 1
    while abs(z) <= erb
        z = z^2 + c
        n += 1
        n > maxiter && return nothing
    end
    N = n
    lstep = log(erb) / sharpness
    twopi = 2 * T(π)
    x = mod(angle(z) / twopi, 1)          # x_N
    bits = zeros(Int, N)
    bits[N] = x >= 1 // 2 ? 1 : 0
    while true
        zn, dzn = orbit_and_derivative(c, n)
        lr = log(abs(zn))
        while lr < 2 * log(erb)
            lr += lstep
            target = complex(lr, twopi * x)          # log of the target value of z_n
            for _ in 1:newton
                d = log(zn) - target
                d = complex(real(d), rem(imag(d), twopi, RoundNearest))
                c -= d * zn / dzn
                zn, dzn = orbit_and_derivative(c, n)
            end
            isfinite(zn) || return nothing
        end
        n == 1 && break
        n -= 1
        zn, _ = orbit_and_derivative(c, n)
        y = mod(angle(zn) / twopi, 1)
        x0 = x / 2; x1 = (x + 1) / 2
        dist(a, b) = abs(rem(a - b, 1, RoundNearest))
        b = dist(y, x1) < dist(y, x0) ? 1 : 0
        bits[n] = b
        x = b == 1 ? x1 : x0
    end
    return bits
end

function orbit_and_derivative(c, n)
    z = c; dz = one(c)
    for _ in 2:n
        dz = 2 * z * dz + 1
        z = z^2 + c
    end
    return z, dz
end

# smallest k ≥ 1 with 2^k θ = θ mod 1 (θ periodic)
function ray_period(θ::Rational)
    x = mod(2θ, 1); k = 1
    while x != θ
        x = mod(2x, 1); k += 1
        k > 10_000 && return 0
    end
    return k
end

"""
    periodic_candidate(bits, p)

θ = 0.(b_1 … b_p) repeating, with the number of leading digits that repeat with period p.
"""
function periodic_candidate(bits, p)
    length(bits) >= p || return (nothing, 0)
    agree = p
    for k in (p+1):length(bits)
        bits[k] == bits[k-p] || break
        agree += 1
    end
    num = foldl((a, b) -> 2a + b, bits[1:p]; init=big(0))
    θ = num // (big(2)^p - 1)
    θ == 1 && (θ = big(0) // 1)
    ray_period(θ) == p || return (nothing, 0)
    return (θ, agree)
end

"""
    each_root_angle(f, c0, p; prec, nsamples=16)

Call f(θ, agree) for candidate angles θ of the parameter rays landing at the root of the
component with center c0 and period p (heuristic), until f returns true; `agree` is the
number of leading digits of the traced ray that repeat with period p. The root is
approximated by following the internal ray of angle 0; rays are traced outwards from
escaping points on circles around it, of radius a fraction of the distance center–root.
Rays are traced in Float64 when the component is large enough. Returns true if f did.
"""
function each_root_angle(f, c0, p; prec::Int, nsamples::Int=16, maxiter::Int=50_000)
    cr, scale = setprecision(BigFloat, prec) do
        c = Complex{BigFloat}(c0); z = zero(c)
        for j in 1:12
            zn, cn, ok = interior_newton(z, c, p, Complex{BigFloat}(1 - big(2.0)^(-j)))
            ok || break
            z, c = zn, cn
        end
        c, abs(c - Complex{BigFloat}(c0))
    end
    tried = Set{Rational{BigInt}}()
    # Directions e^{iπφ} relative to u = (root - center)/|root - center|. At a primitive root
    # (a cusp) the exterior is around φ = 0; at a satellite root the component touches its
    # parent and the exterior is two thin gaps around φ = ±1/2. Then a uniform circle.
    φs = vcat([0.0], [s * (0.5 + d) for d in (0.0, -0.03, 0.03, -0.06, 0.06, -0.1, 0.1) for s in (1, -1)],
              [2j / nsamples for j in sortperm([bitreverse(UInt32(j)) for j in 0:(nsamples-1)]) .- 1])
    for frac in (0.5, 0.2, 0.05, 0.01)
        for φ in φs
            bits = setprecision(BigFloat, prec) do
                u = (cr - Complex{BigFloat}(c0)) / scale
                s = cr + scale * frac * u * cispi(BigFloat(φ))
                small = scale < 1e-9 || p > 40
                exray_out(small ? s : ComplexF64(s); maxiter=maxiter)
            end
            bits === nothing && continue
            θ, agree = periodic_candidate(bits, p)
            (θ === nothing || θ in tried || agree < p + 4) && continue
            push!(tried, θ)
            f(θ, agree) && return true
        end
    end
    return false
end

"""Root angle candidates (all of them, best first), for diagnostics."""
function root_angle_candidates(c0, p; prec::Int, kwargs...)
    found = Pair{Rational{BigInt},Int}[]
    each_root_angle((θ, a) -> (push!(found, θ => a); false), c0, p; prec=prec, kwargs...)
    return sort!(found; by=x -> -x[2])
end

# the identity certificate, with the spider of θ from spider_solve, falling back on the
# unpruned spider iterates (see experiments/identity_sweep.jl)
function certify_angle(θ, k0; maxk::Int=40, maxpoints::Int=100_000)
    θi = θ.den < big(2)^62 ? Rational{Int}(θ) : θ
    r = M.spider_solve(θi; feet=BigFloat)
    id = certify_identity(θi, r.spider, k0.c, k0.err)
    id.ok && return id
    T = M.standardspider(θi; feet=BigFloat)
    for j in 0:maxk
        id = certify_identity(θi, T, k0.c, k0.err)
        id.ok && return id
        sum(length, T.legs) > maxpoints && return id
        j < maxk && (T = M.spidermap(T; prune=false))
    end
    return id
end

"""
    parameter_address(c; pmax=1000, maxiter=10^6, prec=nothing, certify=true)

Decide whether c ∈ M and, for c in a hyperbolic component, find its angled internal address.
See the comment at the top of this file for the steps; returns an [`AddressResult`](@ref).
"""
function parameter_address(c::Complex; pmax::Int=1000, maxiter::Int=1_000_000,
                           prec::Union{Nothing,Int}=nothing, certify::Bool=true)
    cprec = c isa Complex{BigFloat} ? precision(real(c)) : 53
    # 1. exterior
    n = escape_certificate(c; maxiter=min(maxiter, 100_000), prec=max(128, 2cprec))
    n > 0 && return AddressResult(:exterior, "certified escape: |f^$n(0)| > max(2, |c|)"; escape_time=n)
    # 2. interior
    cyc = find_attracting_cycle(c; pmax=pmax, maxiter=maxiter)
    cyc === nothing && return AddressResult(:undecided, "no escape and no attracting cycle found (period ≤ $pmax)")
    p, z, ρ = cyc
    prec = something(prec, max(128, cprec + 64, 3p + 64))
    if p == 1
        k = setprecision(BigFloat, prec) do
            koebe_certify(Complex{BigFloat}(c), 1; prec=prec, center=polish_cycle(z, Complex{BigFloat}(c), 1))
        end
        k.ok || return AddressResult(:undecided, "attracting fixed point not certified: $(k.reason)"; period=1)
        # the main cardioid is the only component of period 1
        return AddressResult(:interior, "main cardioid (certified attracting fixed point)"; period=1,
                             address=AngledInternalAddress([1], Rational[]), certified=true,
                             angle=big(0) // 1, center=zero(Complex{BigFloat}), center_err=big(0))
    end
    # 3. center
    ok, why, k0, nchain = chain_to_center(c, z, ρ, p; prec=prec)
    if !ok
        kc = setprecision(BigFloat, prec) do
            koebe_certify(Complex{BigFloat}(c), p; prec=prec, center=polish_cycle(z, Complex{BigFloat}(c), p))
        end
        return kc.ok ? AddressResult(:interior, "in a component of period $p; center not reached: $why"; period=p) :
                       AddressResult(:undecided, "attracting cycle of period $p not certified: $(kc.reason)"; period=p)
    end
    # 4. angle and 5. identity
    best = Ref{Any}(nothing)
    certified = Ref(false)
    each_root_angle(k0.c, p; prec=prec) do θ, agree
        best[] === nothing && (best[] = θ)
        certify || return true
        certified[] = certify_angle(θ, k0).ok
        certified[] && (best[] = θ)
        return certified[]
    end
    θ = best[]
    θ === nothing && return AddressResult(:interior, "in a component of period $p; no root angle found";
                                          period=p, center=k0.c, center_err=k0.err, chain=nchain)
    reason = certified[] ? "address certified" : certify ? "no candidate angle certified; best guess shown" :
             "address not certified"
    return AddressResult(:interior, reason; period=p, address=AngledInternalAddress(θ), certified=certified[],
                         angle=θ, center=k0.c, center_err=k0.err, chain=nchain)
end

end # module
