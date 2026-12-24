#=
Certificates in ball arithmetic (Arb) for the directory:

- `certify_escape(c)`: c ∉ M.
- `certify_misiurewicz(c̃, q, p)`: a disk around c̃ contains exactly one root of
  f^{q+p}(0) = f^q(0), and at that root the critical point has exact preperiod q and the cycle
  exact period p (so it is a Misiurewicz parameter of type (q, p)).
- `certify_multiplier_point(z̃, c̃, n, ρ)`: a box around (z̃, c̃) contains exactly one solution
  of f_c^n(z) = z, (f_c^n)'(z) = ρ (Krawczyk's method in two variables). For ρ = 1 this
  certifies the root of a primitive component, for ρ = e^{2πi r/q} the point where the r/q
  satellite of a component of period n is attached, and for |ρ| < 1 an interior point.
- `koebe_certify` (KoebeCertificate.jl) for centers and `certify_identity`
  (SpiderCertificate.jl) for which component a center belongs to.

Every function returns a result with `ok`; when `ok` is false nothing is claimed.
=#
module Certificates

using Arblib
using ..KoebeCertificate: ubound, lbound, box, iterate_ball, jets

export certify_escape, certify_misiurewicz, MisiurewiczCertificate, certify_multiplier_point,
       MultiplierCertificate

toacb(c::Complex, prec) = Acb(Arb(BigFloat(real(c); precision = prec); prec = prec),
                              Arb(BigFloat(imag(c); precision = prec); prec = prec); prec = prec)

"""
    certify_escape(c; maxiter=10^5, prec=128, maxprec=8192)

Return n > 0 if ball arithmetic proves |f^n(0)| > max(2, |c|) (then c ∉ M), else 0. When the
ball grows too large before escaping, the computation is repeated with 4× the precision, up to
`maxprec` bits.
"""
function certify_escape(c::Complex; maxiter::Int = 100_000, prec::Int = 128, maxprec::Int = 8192)
    while true
        cb = toacb(c, prec)
        R = max(big(2), ubound(cb))
        z = zero(cb)
        blew = false
        for n in 1:maxiter
            z = z^2 + cb
            lbound(z) > R && return n
            if ubound(z) - lbound(z) > 4    # the ball blew up: undecided at this precision
                blew = true
                break
            end
        end
        # near M the orbit stays near a repelling or parabolic set for a long time and the
        # ball grows like the derivative: retry with more precision
        (blew && 4prec <= maxprec) || return 0
        prec *= 4
    end
end

struct MisiurewiczCertificate
    ok::Bool
    reason::String
    preperiod::Int     # q: f^q(0) is periodic, f^{q-1}(0) is not
    period::Int        # p: exact period of the cycle
    c::Complex{BigFloat}
    radius::BigFloat   # the root lies in the box of half-side `radius` around c
end

# f^n(0) and d/dc f^n(0) for all c in the ball, for n = 0..N
function critical_orbit_balls(c::Acb, N::Int)
    zs = Vector{Acb}(undef, N + 1); ds = Vector{Acb}(undef, N + 1)
    z = zero(c); d = zero(c)
    zs[1] = z; ds[1] = d
    for k in 1:N
        d = 2 * z * d + 1
        z = z^2 + c
        zs[k + 1] = z; ds[k + 1] = d
    end
    return zs, ds
end

"""
    certify_misiurewicz(c̃, q, p; prec, radius=nothing)

Krawczyk's method for g(c) = f_c^{q+p}(0) - f_c^q(0) on a box B around c̃: if
K(B) = c̃ - g(c̃)/g'(c̃) + (1 - g'(B)/g'(c̃))(B - c̃) lies inside B, then B contains exactly one
root of g. Then on B: f^{i+p}(0) ≠ f^i(0) for i < q (exact preperiod q) and
f^{q+d}(0) ≠ f^q(0) for proper divisors d of p (exact period p). Tries radii from `radius` (or
a multiple of the Newton step) downwards.
"""
function certify_misiurewicz(c̃::Complex, q::Int, p::Int; prec::Int = 256, radius = nothing)
    q >= 1 && p >= 1 || throw(ArgumentError("need q ≥ 1 and p ≥ 1"))
    cb = setprecision(() -> Complex{BigFloat}(c̃), BigFloat, prec)
    c0 = toacb(cb, prec)
    zs, ds = critical_orbit_balls(c0, q + p)
    g0 = zs[q + p + 1] - zs[q + 1]
    dg0 = ds[q + p + 1] - ds[q + 1]
    Arblib.contains_zero(dg0) && return MisiurewiczCertificate(false, "g'(c̃) contains 0", q, p, cb, big(NaN))
    step = ubound(g0 / dg0)
    r = radius === nothing ? max(64 * step, BigFloat(2)^(-prec + 32)) : BigFloat(radius)
    for _ in 1:40
        B = box(cb, r, prec)
        zB, dB = critical_orbit_balls(B, q + p)
        dgB = dB[q + p + 1] - dB[q + 1]
        K = c0 - g0 / dg0 + (1 - dgB / dg0) * (B - c0)
        inner = box(cb, r * (1 - big(2.0)^(-20)), prec)
        if Arblib.contains(inner, K)
            for i in 0:(q - 1)
                Arblib.contains_zero(zB[i + p + 1] - zB[i + 1]) &&
                    return MisiurewiczCertificate(false, "cannot exclude preperiod $i", q, p, cb, r)
            end
            for d in 1:(p - 1)
                p % d == 0 || continue
                Arblib.contains_zero(zB[q + d + 1] - zB[q + 1]) &&
                    return MisiurewiczCertificate(false, "cannot exclude period $d", q, p, cb, r)
            end
            return MisiurewiczCertificate(true, "certified (Krawczyk)", q, p, cb, r)
        end
        r /= 4
        r < 2 * step && break
    end
    return MisiurewiczCertificate(false, "Krawczyk test failed", q, p, cb, r)
end

struct MultiplierCertificate
    ok::Bool
    reason::String
    period::Int
    c::Complex{BigFloat}
    z::Complex{BigFloat}
    radius::BigFloat   # c lies in the box of half-side `radius` around `c` (z likewise)
end

"""
    certify_multiplier_point(z̃, c̃, n, ρ; prec)

Krawczyk's method in C² for G(z, c) = (f_c^n(z) - z, (f_c^n)'(z) - ρ) on the box
X = (z̃ ± r) × (c̃ ± r): with Y ≈ DG(z̃, c̃)⁻¹, if
K(X) = x̃ - Y G(x̃) + (I - Y DG(X))(X - x̃) ⊂ X then X contains exactly one solution.
`ρ` is a complex number or a `Rational` r/q, meaning ρ = e^{2πi r/q} exactly.
"""
function certify_multiplier_point(z̃::Complex, c̃::Complex, n::Int, ρ; prec::Int = 256)
    zc, cc = setprecision(BigFloat, prec) do
        Complex{BigFloat}(z̃), Complex{BigFloat}(c̃)
    end
    ρb = if ρ isa Rational
        Acb(cospi(2 * Arb(ρ; prec = prec)), sinpi(2 * Arb(ρ; prec = prec)); prec = prec)
    else
        toacb(ρ, prec)
    end
    x1 = toacb(zc, prec); x2 = toacb(cc, prec)
    J0 = jets(x1, x2, n)
    G1 = J0.F - x1; G2 = J0.Fz - ρb
    # approximate inverse of the Jacobian at the midpoint (floating point is enough for Y)
    a11 = Arblib.midpoint(Acb, J0.Fz - 1); a12 = Arblib.midpoint(Acb, J0.Fc)
    a21 = Arblib.midpoint(Acb, J0.Fzz); a22 = Arblib.midpoint(Acb, J0.Fzc)
    det = a11 * a22 - a12 * a21
    Arblib.contains_zero(det) &&
        return MultiplierCertificate(false, "singular Jacobian", n, cc, zc, big(NaN))
    # Y may be any fixed matrix; balls around an approximate inverse are fine (K encloses the
    # Krawczyk operator for every matrix in them)
    Y11 = a22 / det; Y12 = -a12 / det
    Y21 = -a21 / det; Y22 = a11 / det
    s1 = Y11 * G1 + Y12 * G2; s2 = Y21 * G1 + Y22 * G2
    step = max(ubound(s1), ubound(s2))
    r = max(64 * step, BigFloat(2)^(-prec + 32))
    for _ in 1:40
        X1 = box(zc, r, prec); X2 = box(cc, r, prec)
        J = jets(X1, X2, n)
        D11 = J.Fz - 1; D12 = J.Fc; D21 = J.Fzz; D22 = J.Fzc
        M11 = 1 - (Y11 * D11 + Y12 * D21); M12 = -(Y11 * D12 + Y12 * D22)
        M21 = -(Y21 * D11 + Y22 * D21); M22 = 1 - (Y21 * D12 + Y22 * D22)
        d1 = X1 - x1; d2 = X2 - x2
        K1 = x1 - s1 + M11 * d1 + M12 * d2
        K2 = x2 - s2 + M21 * d1 + M22 * d2
        in1 = box(zc, r * (1 - big(2.0)^(-20)), prec); in2 = box(cc, r * (1 - big(2.0)^(-20)), prec)
        if Arblib.contains(in1, K1) && Arblib.contains(in2, K2)
            return MultiplierCertificate(true, "certified (Krawczyk)", n, cc, zc, r)
        end
        r /= 4
        r < 2 * step && break
    end
    return MultiplierCertificate(false, "Krawczyk test failed", n, cc, zc, r)
end

end # module
