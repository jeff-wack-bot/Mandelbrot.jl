#=
Numerical algorithms for f_c(z) = z² + c in any floating-point type: Float64 for speed and
BigFloat for arbitrary precision. BigFloat arithmetic rounds to the *global* precision, not
to the precision of its operands, so every function that works in BigFloat takes `prec` and
runs inside `setprecision`.

These are the numerical halves of the directory: external angle → parameter
(parameter rays traced inwards, Newton's method for centers and Misiurewicz points,
multiplier coordinates) and parameter → external angle (rays traced outwards). The
certificates in certify/ turn their answers into proofs where possible.

Sources: the ray-tracing schemes follow C. Heiland-Allen's mandelbrot-numerics (m_d_exray_in,
m_d_exray_out, m_d_nucleus, m_d_interior); they were first written for spiderlab/GroundTruth.jl
and spiderlab/ParameterAddress.jl, which now call these.
=#

withprec(f, ::Type{BigFloat}, prec::Integer) = setprecision(f, BigFloat, prec)
withprec(f, ::Type, prec) = f()

"""
    angletype(θ::Rational)

`(l, k)`: the preperiod and period of θ under doubling (exact).
"""
function angletype(θ::Rational)
    o = orbit(double, mod(θ, 1))
    return (o.preperiod, o.period)
end

# 2^m θ mod 1 as a float of type T (exact rational doubling, or digits of a lazy expansion)
anglefloat(::Type{T}, θ::Rational, m::Integer) where {T} = T(doublings(θ, m))
function anglefloat(::Type{T}, θ::AbstractSequence{Digit{2}}, m::Integer) where {T}
    n = T === BigFloat ? precision(BigFloat) + 8 : 60
    x = zero(T); w = one(T)
    for i in 1:n
        w /= 2
        Int(θ[m + i]) == 1 && (x += w)
    end
    return x
end

"""
    ParameterRay(θ, T=BigFloat; prec=256, sharpness=8, er=2^16)

A parameter ray R_M(θ) being traced inwards (Newton's method, Heiland-Allen's exray_in). `θ`
is a `Rational` or a (lazy) binary expansion. `advance!(R, n)` continues for n more levels;
at level m the point c satisfies f_c^m(0) = r e^{2πi 2^{m-1}θ} with r between er and √er, so
the potential of c is about log(er)/2^m. `R.c` is the current point.
"""
mutable struct ParameterRay{T<:AbstractFloat,A}
    angle::A
    c::Complex{T}
    level::Int
    sharpness::Int
    er::T
    prec::Int
end

function ParameterRay(θ, ::Type{T} = BigFloat; prec::Int = 256, sharpness::Int = 8, er = 2.0^16) where {T}
    withprec(T, prec) do
        e = T(er)
        c = e * cispi(2 * anglefloat(T, θ, 0))
        ParameterRay{T,typeof(θ)}(θ, c, 0, sharpness, e, prec)
    end
end

struct RayPrecisionLoss <: Exception
    level::Int
end

function advance!(R::ParameterRay{T}, levels::Integer; maxprec::Int = 1 << 16) where {T}
    # Ray points at level m are about 2^{-m} apart in scale, so deep rays need more bits. How
    # many depends on the angle (a ray of preperiod 24, period 40 failed at level 256 with
    # 194 bits, while centers of period 256 trace to level 768 with 576), so the precision is
    # raised when Newton's method actually fails. By then the ray point has already drifted
    # (resuming from the last level fails again at the same level), so the ray is traced again
    # from the start at twice the precision; the total cost is at most a few times that of
    # the final pass.
    target = R.level + levels
    while R.level < target
        try
            _advance!(R, target - R.level)
        catch e
            (e isa RayPrecisionLoss && T === BigFloat && 2R.prec <= maxprec) ||
                (e isa RayPrecisionLoss ? error("parameter ray: Newton's method failed at level $(e.level)") : rethrow())
            R.prec *= 2
            R.level = 0
            R.c = withprec(T, R.prec) do
                Complex{T}(R.er * cispi(2 * anglefloat(T, R.angle, 0)))
            end
        end
    end
    return R
end

function _advance!(R::ParameterRay{T}, levels::Integer) where {T}
    withprec(T, R.prec) do
        c = R.c
        tol = eps(T) * 2^20
        for _ in 1:levels
            m = R.level + 1
            φ = anglefloat(T, R.angle, m - 1)
            u = cispi(2 * φ)
            for j in 1:R.sharpness
                r = R.er^(T(1 // 2)^(T(j) / R.sharpness))
                t = r * u
                for _ in 1:64
                    z = zero(c); dz = zero(c)
                    for _ in 1:m
                        dz = 2z * dz + 1
                        z = z^2 + c
                    end
                    δ = (z - t) / dz
                    isfinite(δ) || throw(RayPrecisionLoss(m))
                    c -= δ
                    abs(δ) < tol * max(1, abs(c)) && break
                end
            end
            R.level = m
            R.c = c        # kept per level, so that a retry resumes from the last good level
        end
    end
    return R
end

"""
    nucleus(c0, p; prec, maxit=200)

Newton's method for f_c^p(0) = 0 from `c0`. Returns `(c, converged)`.
"""
function nucleus(c0::Complex{T}, p::Integer; prec::Int = T === BigFloat ? precision(real(c0)) : 53,
                 maxit::Int = 200) where {T}
    withprec(T, prec) do
        c = Complex{T}(c0)
        tol = eps(T) * 2^8
        stag = eps(T)^(3 // 4)
        last = T(Inf)
        for _ in 1:maxit
            z = zero(c); dz = zero(c)
            for _ in 1:p
                dz = 2z * dz + 1
                z = z^2 + c
            end
            iszero(z) && return (c, true)
            δ = z / dz
            isfinite(δ) || return (c, false)
            c -= δ
            step = abs(δ) / max(1, abs(c))
            step <= tol && return (c, true)
            step <= stag && step >= last / 2 && return (c, true)   # rounding noise (long periods)
            last = step
        end
        return (c, false)
    end
end

"""
    misiurewicz(c0, q, p; prec, maxit=300)

Newton's method for f_c^{q+p}(0) = f_c^q(0) (critical point of preperiod q, cycle period dividing
p), deflated by the roots of f^{i+p}(0) = f^i(0) for i < q. Returns `(c, converged)`.
"""
function misiurewicz(c0::Complex{T}, q::Integer, p::Integer;
                     prec::Int = T === BigFloat ? precision(real(c0)) : 53, maxit::Int = 300) where {T}
    withprec(T, prec) do
        c = Complex{T}(c0)
        tol = eps(T) * 2^8
        zs = Vector{Complex{T}}(undef, q + p + 1)
        dzs = similar(zs)
        for _ in 1:maxit
            z = zero(c); dz = zero(c)
            zs[1] = z; dzs[1] = dz
            for k in 1:(q + p)
                dz = 2z * dz + 1
                z = z^2 + c
                zs[k + 1] = z; dzs[k + 1] = dz
            end
            g = zs[q + p + 1] - zs[q + 1]
            iszero(g) && return (c, true)
            r = (dzs[q + p + 1] - dzs[q + 1]) / g
            for i in 0:(q - 1)
                h = zs[i + p + 1] - zs[i + 1]
                iszero(h) && continue
                r -= (dzs[i + p + 1] - dzs[i + 1]) / h
            end
            δ = 1 / r
            isfinite(δ) || return (c, false)
            c -= δ
            abs(δ) <= tol * max(1, abs(c)) && return (c, true)
        end
        return (c, false)
    end
end

"""
    criticalorbittype(c, qmax, pmax; tol)

The smallest (q, p) (by q + p, then q) with |f^{q+p}(0) - f^q(0)| ≤ tol·(1 + |f^q(0)|), i.e.
the numerical preperiod q and period p of the critical point; q = 0 for a center. Returns
`nothing` if there is none with q ≤ qmax, p ≤ pmax.
"""
function criticalorbittype(c::Complex{T}, qmax::Integer, pmax::Integer;
                           tol = sqrt(eps(T))) where {T}
    zs = Vector{Complex{T}}(undef, qmax + pmax + 1)
    z = zero(c); zs[1] = z
    for k in 1:(qmax + pmax)
        z = z^2 + c
        zs[k + 1] = z
    end
    best = nothing
    for total in 1:(qmax + pmax), q in 0:min(qmax, total - 1)
        p = total - q
        p <= pmax || continue
        abs(zs[q + p + 1] - zs[q + 1]) <= tol * (1 + abs(zs[q + 1])) && return (q, p)
    end
    return best
end

"""
    size_estimate(c, p)

Heiland-Allen's estimate of the size of the hyperbolic component with nucleus c and period p:
1/|β λ²| with λ = ∏_{k<p} 2z_k and β = Σ_k 1/∏_{j≤k} 2z_j.
"""
function size_estimate(c::Complex{T}, p::Integer) where {T}
    z = c; l = one(c); b = one(c)
    for _ in 1:(p - 1)
        l *= 2z
        b += 1 / l
        z = z^2 + c
    end
    return abs(1 / (b * l^2))
end

# f_c^n and its derivatives in z and c at the point z
function jets(z, c, n::Integer)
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

iterate_f(z, c, n) = (for _ in 1:n; z = z^2 + c; end; z)

"""
    interior_newton(z, c, p, ρ; maxit=60)

Newton's method in (z, c) for f_c^p(z) = z, (f_c^p)'(z) = ρ. Returns `(z, c, converged)`.
"""
function interior_newton(z, c, p, ρ; maxit::Int = 60)
    T = real(typeof(c))
    tol = 64 * eps(T)
    # For long cycles rounding errors make the last Newton steps noisy: also accept a step that
    # no longer decreases once it is below eps^(3/4) (relative)
    stag = eps(T)^(3 // 4)
    last = T(Inf)
    for _ in 1:maxit
        J = jets(z, c, p)
        G1 = J.F - z; G2 = J.Fz - ρ
        a11 = J.Fz - 1; a12 = J.Fc; a21 = J.Fzz; a22 = J.Fzc
        det = a11 * a22 - a12 * a21
        dz = (G1 * a22 - a12 * G2) / det
        dc = (a11 * G2 - a21 * G1) / det
        (isfinite(dz) && isfinite(dc)) || return (z, c, false)
        z -= dz; c -= dc
        step = (abs(dz) + abs(dc)) / (1 + abs(z) + abs(c))
        step <= tol && return (z, c, true)
        step <= stag && step >= last / 2 && return (z, c, true)
        last = step
    end
    return (z, c, false)
end

"""
    interior_point(c0, p, ρ; prec, steps=16)

The parameter with multiplier ρ (|ρ| ≤ 1) in the hyperbolic component of period p with center
c0: the point at internal coordinate ρ (internal angle arg(ρ)/2π, internal radius |ρ|).
ρ = 1 is the root of the component, and ρ = e^{2πi r/q} the root of its r/q satellite.
Continues (z, c) from the center (z = 0, ρ = 0) along t ↦ tρ with Newton's method.
Returns `(c, z, converged)` with z a point of the cycle.
"""
function interior_point(c0::Complex{T}, p::Integer, ρ; prec::Int = T === BigFloat ? precision(real(c0)) : 53,
                        steps::Int = 16) where {T}
    withprec(T, prec) do
        c = Complex{T}(c0); z = zero(c)
        ρT = Complex{T}(ρ)
        for j in 1:steps
            t = T(j) / steps
            # approach |ρ| = 1 geometrically: Newton's method converges more slowly near ∂W
            zn, cn, ok = interior_newton(z, c, p, t * ρT)
            ok || return (c, z, false)
            z, c = zn, cn
        end
        return (c, z, true)
    end
end

"""
    find_attracting_cycle(c; pmax=1000, maxiter=10^6)

Heuristic search for the attracting cycle of f_c: iterate the critical orbit, then try
Newton's method for f^p(z) = z for p = 1, 2, … from the current orbit point. Returns
`(p, z, ρ)` (period, a point of the cycle, multiplier) or `nothing`. Since f_c has at most one
attracting cycle, the first p for which Newton finds a fixed point of f^p with |ρ| < 1 is its
exact period (proved afterwards by the Koebe certificate).
"""
function find_attracting_cycle(c::Complex; pmax::Int = 1000, maxiter::Int = 1_000_000)
    z = zero(c)
    done = 0
    T = real(typeof(c))
    tol = 64 * eps(T)
    for N in (100, 1_000, 10_000, 100_000, 1_000_000)
        N > maxiter && break
        for _ in (done + 1):N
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
                # Newton for f^d can miss its tolerance through rounding, which makes the
                # search skip to a multiple of the period: reduce to the smallest d | p with
                # f^d(w) ≈ w.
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

# Newton's method for f_c^p(z) = z with c fixed, in the precision of c
function polish_cycle(z, c, p; maxit::Int = 50)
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

function orbit_and_derivative(c, n)
    z = c; dz = one(c)
    for _ in 2:n
        dz = 2 * z * dz + 1
        z = z^2 + c
    end
    return z, dz
end

"""
    exray_out(c; sharpness=8, er=256, newton=2, maxiter=100_000)

Trace the parameter ray through the exterior point c outwards and return the binary digits
b₁ b₂ … b_N of its external angle, N = the escape time of c (`nothing` if c does not escape
within `maxiter`). Works in the precision of c (which must be set globally for BigFloat).

Along the ray, z_n = f_c^{n-1}(c) satisfies Φ_c(z_n) = Φ_M(c)^{2^{n-1}}, so for large |z_n|
the angle of z_n (in turns) is x_n ≈ 2^{n-1}θ mod 1 = 0.b_n b_{n+1}…. At level n, c moves so
that z_n = r e^{2πi x_n} for radii from er to er² (Newton's method on log z_n), then drops to
level n - 1: of the two angles (x_n + b)/2 with doubling x_n, take the one closer to the angle
of z_{n-1}. Fixing the target angle from the digits read so far keeps errors from
accumulating (Heiland-Allen's m_d_exray_out).
"""
function exray_out(c::Complex{T}; sharpness::Int = 8, er = 256.0, newton::Int = 2,
                   maxiter::Int = 100_000) where {T<:AbstractFloat}
    erb = T(er)
    z = c; n = 1
    while abs(z) <= erb
        z = z^2 + c
        n += 1
        n > maxiter && return nothing
    end
    N = n
    lstep = log(erb) / sharpness
    twopi = 2 * T(π)
    x = mod(angle(z) / twopi, 1)
    bits = zeros(Int, N)
    bits[N] = x >= 1 // 2 ? 1 : 0
    while true
        zn, dzn = orbit_and_derivative(c, n)
        lr = log(abs(zn))
        while lr < 2 * log(erb)
            lr += lstep
            target = complex(lr, twopi * x)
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

"""
    dynamic_ray(c, θ, depth; prec, sharpness=8, er=2^16)

The point at level `depth` of the dynamic ray of angle θ of f_c: w with
f_c^depth(w) = r e^{2πi 2^depth θ}, r ≈ √er, found by Newton's method level by level from
w = er e^{2πiθ}. Used to check where a dynamic ray lands (e.g. that the ray θ lands at the
critical value of a Misiurewicz parameter, which happens iff the parameter ray θ lands at c).
"""
function dynamic_ray(c::Complex{T}, θ, depth::Integer; prec::Int = T === BigFloat ? precision(real(c)) : 53,
                     sharpness::Int = 8, er = 2.0^16) where {T}
    withprec(T, prec) do
        e = T(er)
        cc = Complex{T}(c)
        w = e * cispi(2 * anglefloat(T, θ, 0))
        tol = eps(T) * 2^20
        for m in 1:depth
            u = cispi(2 * anglefloat(T, θ, m))
            for j in 1:sharpness
                # at level m: f^m(w) = r e^{2πi 2^m θ}, r from er^2 down to er
                r = e^(2 * T(1 // 2)^(T(j) / sharpness))
                t = r * u
                for _ in 1:64
                    z = w; dz = one(w)
                    for _ in 1:m
                        dz = 2z * dz
                        z = z^2 + cc
                    end
                    δ = (z - t) / dz
                    isfinite(δ) || error("dynamic ray: Newton's method failed at level $m")
                    w -= δ
                    abs(δ) < tol * max(1, abs(w)) && break
                end
            end
        end
        return w
    end
end
