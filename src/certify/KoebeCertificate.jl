# A posteriori certificate for a center of a hyperbolic component of the Mandelbrot set.
#
# Given a candidate parameter c̃ (from the spider, Newton, or anywhere) and a period p,
# `koebe_certify(c̃, p)` tries to prove, with ball arithmetic (Arb), that
#
#   1. f_c̃(z) = z² + c̃ has an attracting cycle of exact period p, so c̃ lies in a
#      hyperbolic component W of period p;
#   2. W contains the disk D(c̃, inradius);
#   3. the center c₀ of W (the unique c ∈ W with f_c^p(0) = 0) satisfies |c₀ - c̃| ≤ err.
#
# Step 1 uses the contraction mapping theorem on a disk around the critical value of f^p
# (or around a given point of the cycle), steps 2 and 3 use the Koebe quarter theorem and the growth theorem applied to the
# inverse of the multiplier map (Douady–Hubbard). The derivation is in
# spiderlab/writeup/koebe_certificate.tex. Nothing here identifies *which* period-p
# component W is; that needs a combinatorial check (see the writeup).
module KoebeCertificate

using Arblib

export koebe_certify, KoebeResult

struct KoebeResult
    ok::Bool
    reason::String
    period::Int
    c::Complex{BigFloat}      # the candidate c̃, unchanged
    err::BigFloat             # |c₀ - c̃| ≤ err
    inradius::BigFloat        # D(c̃, inradius) ⊂ W
    w_upper::BigFloat         # |ρ(c̃)| ≤ w_upper, ρ = multiplier of the attracting cycle
    box_radius::BigFloat      # radius of the trapping disk that worked
end

failure(reason, p, c) = KoebeResult(false, reason, p, c, big(NaN), big(NaN), big(NaN), big(NaN))

# Upper and lower bounds of |x| over the ball x. Arb returns them as exact Arf numbers;
# convert with enough bits that the conversion to BigFloat is exact.
exact(x::Arf) = setprecision(() -> BigFloat(x), BigFloat, max(Arblib.precision(x), 64) + 64)
ubound(x::Union{Acb,Arb}) = exact(Arblib.abs_ubound(Arf, x))
lbound(x::Union{Acb,Arb}) = exact(Arblib.abs_lbound(Arf, x))

# the box with midpoint m and half-side r in both the real and imaginary direction
function box(m::Complex{BigFloat}, r::BigFloat, prec::Int)
    re = Arblib.add_error!(Arb(real(m); prec=prec), Arb(r; prec=prec))
    im = Arblib.add_error!(Arb(imag(m); prec=prec), Arb(r; prec=prec))
    return Acb(re, im; prec=prec)
end

"""
    jets(z, c, n)

Enclosures of F = f_c^n(z) and of its derivatives F_z, F_zz, F_c, F_zc, for all z in the
ball `z` (c is a ball too). Forward recursion, with z_{k+1} = z_k^2 + c:
    (F_z)'  = 2 z_k F_z,                 F_z(0)  = 1
    (F_zz)' = 2 F_z^2 + 2 z_k F_zz,      F_zz(0) = 0
    (F_c)'  = 2 z_k F_c + 1,             F_c(0)  = 0
    (F_zc)' = 2 F_z F_c + 2 z_k F_zc,    F_zc(0) = 0
(the primes denote one step k -> k+1; all right-hand sides use the values at step k).
"""
function jets(z::Acb, c::Acb, n::Int)
    F = copy(z); Fz = one(z); Fzz = zero(z); Fc = zero(z); Fzc = zero(z)
    for _ in 1:n
        Fzz = 2 * Fz^2 + 2 * F * Fzz
        Fzc = 2 * Fz * Fc + 2 * F * Fzc
        Fz = 2 * F * Fz
        Fc = 2 * F * Fc + 1
        F = F^2 + c
    end
    return (; F, Fz, Fzz, Fc, Fzc)
end

iterate_ball(z::Acb, c::Acb, n::Int) = (for _ in 1:n; z = z^2 + c; end; z)

proper_divisors(p::Int) = [d for d in 1:(p-1) if p % d == 0]

"""
    koebe_certify(c̃, p; prec, shrink=20, tries=60 + 2p)

Try to certify that c̃ lies in a hyperbolic component W of exact period p, and bound the
distance from c̃ to the center of W and from c̃ to the boundary of W. The trapping disk is
centered at f^p(0) (good near the center of W) unless `center`, a point near the attracting
cycle, is given; where the box is centered is a heuristic and does not affect the proof. Returns a
[`KoebeResult`](@ref); when `ok` is false, `reason` says which step failed (nothing is
claimed then).
"""
function koebe_certify(c̃::Complex, p::Int; prec::Int=max(128, 3p + 64,
                       c̃ isa Complex{BigFloat} ? precision(real(c̃)) + 64 : 0),
                       shrink::Int=20, tries::Int=60 + 2p, center=nothing)
    p >= 1 || throw(ArgumentError("period must be positive"))
    cb = setprecision(BigFloat, prec) do
        Complex{BigFloat}(c̃)
    end
    c = Acb(real(cb), imag(cb); prec=prec)

    # Heuristic choice of the box (not part of the proof): around z̃ = f^p(0), the critical
    # value of f^p, with half-side a fraction of 1/|a|, a = (f^p)''(0)/2 = ∏_{i=1}^{p-1} 2 f^i(0).
    zt, a = setprecision(BigFloat, prec) do
        z = zero(cb); a = one(cb)
        for i in 1:p
            z = z^2 + cb
            i < p && (a *= 2z)
        end
        z, a
    end
    iszero(a) && return failure("degenerate: f^i(0) = 0 for some i < p", p, cb)
    r = setprecision(BigFloat, prec) do
        1 / (4 * abs(a))
    end
    if center !== nothing
        # Away from the center of W the critical value is no longer near the attracting
        # cycle: put the box around a point z of the cycle instead (e.g. from Newton's
        # method), with half-side about (1 - |ρ|)/|(f^p)''(z)|, where (f^p)' ≤ (1+|ρ|)/2.
        zt, r = setprecision(BigFloat, prec) do
            z0 = Complex{BigFloat}(center)
            z = z0; d = one(z0); dd = zero(z0)
            for _ in 1:p
                dd = 2 * d^2 + 2 * z * dd
                d = 2 * z * d
                z = z^2 + cb
            end
            z0, max(1 - abs(d), BigFloat(2)^(-prec ÷ 2)) / (2 * abs(dd) + 1)
        end
    end

    # Step 1: a disk D = D(m, r) that f^p maps into itself, with |(f^p)'| ≤ K < 1 on D.
    # By the mean value inequality, |f^p(z) - m| ≤ |f^p(m) - m| + K|z - m| on D, so
    # e + K r ≤ r (e an upper bound of |f^p(m) - m|) gives f^p(D) ⊂ D; K is bounded over
    # the box of half-side r around m, which contains D. (A box Q with f^p(Q) ⊂ Q tested in
    # rectangular ball arithmetic fails once |ρ| > 1/√2: f^p rotates by arg ρ and the
    # bounding rectangle of the image of a square is up to √2 times larger.)
    mball = Acb(real(zt), imag(zt); prec=prec)
    e = ubound(iterate_ball(mball, c, p) - mball)
    Q = nothing
    k = big(NaN)
    for _ in 1:tries
        Qt = box(zt, r, prec)
        K = ubound(jets(Qt, c, p).Fz)
        if K < 1 && e <= (1 - K) * r * (1 - big(2.0)^(-40))
            Q = Qt; k = K
            break
        end
        r /= 2
    end
    # (The ball bound of (f^p)' over the box overestimates by a factor that grows with p, as
    # wrapping accumulates over the p steps: about 2^73 at p = 192. It shrinks as the box
    # does, so the number of halvings allowed grows with p.)
    Q === nothing && return failure("no trapping disk found", p, cb)
    box_r = r

    # The fixed point z* of f^p in D is attracting and unique there, and by the contraction
    # mapping principle |z* - m| ≤ e/(1 - K): Z is a box containing that disk.
    zr = setprecision(BigFloat, prec) do
        e / (1 - k) * (1 + big(2.0)^(-40)) + BigFloat(2)^(-prec + 8) * (1 + abs(zt))
    end
    Z = box(zt, min(zr, r), prec)
    for _ in 1:shrink
        Znew = iterate_ball(Z, c, p)
        Arblib.contains(Z, Znew) || break
        Z = Znew
    end

    # Exact period: if f^d(z*) = z* for a proper divisor d of p, then f^d(Z) meets Z.
    for d in proper_divisors(p)
        Arblib.overlaps(iterate_ball(Z, c, d), Z) &&
            return failure("cannot exclude period $d (f^$d(Z) meets Z)", p, cb)
    end

    # Step 2: enclosures of the multiplier w = ρ(c̃) and of ρ'(c̃).
    J = jets(Z, c, p)
    w = J.Fz
    one_minus = 1 - J.Fz
    Arblib.contains_zero(one_minus) && return failure("1 - F_z contains 0", p, cb)
    zprime = J.Fc / one_minus
    rhoprime = J.Fzz * zprime + J.Fzc
    wu = ubound(w)
    wu < 1 || return failure("|w| not < 1", p, cb)
    Dl = lbound(rhoprime)
    Du = ubound(rhoprime)
    Dl > 0 || return failure("ρ'(c̃) contains 0", p, cb)

    # Step 3: Koebe quarter theorem and growth theorem (rounded outward / inward).
    # Ball arithmetic on the exact bounds wu, Dl, Du; then take the safe end of each ball.
    W = Arb(wu; prec=prec); A = Arb(Dl; prec=prec); B = Arb(Du; prec=prec)
    inradius = lbound((1 - W^2) / (4 * B))
    err = ubound(W * (1 + W) / ((1 - W) * A))
    return KoebeResult(true, "certified", p, cb, err, inradius, wu, box_r)
end

end # module
