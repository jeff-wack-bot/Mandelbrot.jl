# Certificate that a center c₀ of a hyperbolic component of period n is the parameter
# of the periodic angle θ (the parameter of the unique fixed point of the spider map
# σ_θ, Hubbard–Schleicher Thm 7.7).
#
# Input: θ, a spider S from the spider iteration, and a ball |c₀ - c̃| ≤ E around the
# center (from KoebeCertificate.koebe_certify, which also proves c₀ has exact period n).
# We build the θ-spider T whose legs are those of S, with each foot moved to the exact
# orbit point z_k = 2(f^{k}(0)/c₀ - 1) of c₀, and check with ball arithmetic that
#
#   (1) T is a θ-spider: legs are disjoint simple arcs to ∞ in the right circular order;
#   (2) σ_θ(T) has the same feet as T (the sector rule of HS §3 picks z_j);
#   (3) every leg of σ_θ(T) is homotopic to the corresponding leg of T in the plane
#       minus all feet (with spinning allowed at both ends).
#
# By Wilton, Lemma 8.3, (1)-(3) give an isotopy from σ_θ(T) to T, so T is the fixed point
# of σ_θ and c₀ is the parameter of θ. Every geometric predicate is decided with Arb
# balls; anything undecided makes the certificate fail (never succeed).
# The derivation is in spiderlab/writeup/koebe_certificate.tex, section "Step 4: which component".
module SpiderCertificate

using Arblib
using ..Mandelbrot
using ..Mandelbrot: Spider, KneadingSymbol

export certify_identity, IdentityResult

struct IdentityResult
    ok::Bool
    reason::String
    twists::Vector{Int}      # the power b of the loop at ∞ found for each leg (diagnostic)
    refinements::Int         # chord subdivisions in the lifts
end
fail(reason, refinements=0) = IdentityResult(false, reason, Int[], refinements)

#---------------------------------------------------------------------------
# tri-state signs and basic predicates on balls

sgn(x::Arb) = Arblib.ispositive(x) ? 1 : (Arblib.isnegative(x) ? -1 : 0)
cross(a::Acb, b::Acb) = real(a) * imag(b) - imag(a) * real(b)
dot(a::Acb, b::Acb) = real(a) * real(b) + imag(a) * imag(b)

# midpoint as ComplexF64 and an upper bound for the radius, for cheap prefiltering
mid(a::Acb) = ComplexF64(Float64(Arblib.midref(real(a))), Float64(Arblib.midref(imag(a))))
rad(a::Acb) = Float64(Arblib.radref(real(a))) + Float64(Arblib.radref(imag(a)))

# :no if the closed segments [a,b] and [c,d] are certainly disjoint, :yes if they certainly
# cross at a single interior point of both, :unknown otherwise
function seg_relation(a::Acb, b::Acb, c::Acb, d::Acb)
    d1 = sgn(cross(b - a, c - a)); d2 = sgn(cross(b - a, d - a))
    d3 = sgn(cross(d - c, a - c)); d4 = sgn(cross(d - c, b - c))
    (d1 * d2 == 1 || d3 * d4 == 1) && return :no
    (d1 * d2 == -1 && d3 * d4 == -1) && return :yes
    return :unknown
end

# cheap rigorous prefilter: bounding boxes (inflated by a margin far above the ball radii)
struct BBox
    xlo::Float64; xhi::Float64; ylo::Float64; yhi::Float64
end
function bbox(a::Acb, b::Acb, margin::Float64)
    p, q = mid(a), mid(b)
    m = margin * (1 + max(abs(p), abs(q)))
    BBox(min(real(p), real(q)) - m, max(real(p), real(q)) + m,
         min(imag(p), imag(q)) - m, max(imag(p), imag(q)) + m)
end
disjoint(A::BBox, B::BBox) = A.xhi < B.xlo || B.xhi < A.xlo || A.yhi < B.ylo || B.yhi < A.ylo

# lower bound for the distance from p to the segment [a,b] (rounded to Float64; callers
# only use half of it)
function dist_lower(p::Acb, a::Acb, b::Acb)
    d = b - a
    l2 = dot(d, d)
    Arblib.ispositive(l2) || return Float64(Arblib.abs_lbound(Arf, p - a))
    t = dot(p - a, d) / l2
    x = if Arblib.isnegative(t)
        Arblib.abs_lbound(Arf, p - a)
    elseif Arblib.ispositive(t - 1)
        Arblib.abs_lbound(Arf, p - b)
    else
        Arblib.abs_lbound(Arf, cross(d, p - a) / sqrt(l2))   # distance to the line
    end
    return Float64(x)
end

#---------------------------------------------------------------------------
# legs of T and their cut segments

struct Cut
    leg::Int
    a::Acb          # segments are oriented from ∞ towards the foot
    b::Acb
    box::BBox
end

#---------------------------------------------------------------------------
# lifting under p_λ(z) = λ(1 + z/2)^2, in the coordinate u = 1 + z/2 (so u^2 = p_λ(z)/λ)

# a square root of v (either one); avoids the branch cut of the principal root
rootof(v::Acb) = Arblib.isnegative(real(v)) ? Acb(0, 1; prec=precision(v)) * sqrt(-v) : sqrt(v)

# the root of vb continuing ua along a straight segment that misses 0, or nothing if the
# choice cannot be decided
function nextroot(ua::Acb, vb::Acb)
    w = rootof(vb)
    s = sgn(real(conj(ua) * w))
    s == 0 && return nothing
    return s > 0 ? w : -w
end

# :no if u is certainly outside the closed region between the chord [ua,ub] and the lift
# (u^2 ∈ [va,vb]) of the segment [va,vb]; :maybe otherwise (HS normalization, §9 of HS)
function lens(u::Acb, ua::Acb, ub::Acb, va::Acb, vb::Acb)
    o = sgn(cross(ua, ub))
    o == 0 && return sagitta(u, ua, ub)
    (sgn(cross(ua, u)) * o == -1 || sgn(cross(u, ub)) * o == -1 ||
     sgn(cross(ub - ua, u - ua)) * o == -1) && return :no
    d = vb - va
    sgn(cross(d, u * u - va)) * sgn(cross(d, -va)) == 1 && return :no
    return sagitta(u, ua, ub)
end

# Second test, for nearly straight arcs. The tangent of u = √v along the arc has direction
# (vb - va)/u, so it turns by φ = |arg(ub/ua)| < π/2 in total; a convex arc over a chord of
# length ℓ whose tangents make angles ≤ φ with the chord stays within (ℓ/2)tan φ of it.
function sagitta(u::Acb, ua::Acb, ub::Acb)
    q = conj(ua) * ub
    sgn(real(q)) == 1 || return :maybe
    h = abs(ub - ua) / 2 * abs(imag(q)) / real(q)
    d = ub - ua
    l2 = dot(d, d)
    Arblib.ispositive(l2) || return :maybe
    t = dot(u - ua, d) / l2
    dist = if Arblib.isnegative(t)
        abs(u - ua)
    elseif Arblib.ispositive(t - 1)
        abs(u - ub)
    else
        abs(cross(d, u - ua)) / sqrt(l2)
    end
    return sgn(dist - h) == 1 ? :no : :maybe
end

mutable struct LiftState
    marks::Vector{Acb}     # the feet in the u coordinate
    refinements::Int
    maxdepth::Int
end

# Push onto U the lift of [va, vb] (ending at a vertex continuing U[end] = ua). `skip` is the
# index of a mark that is an endpoint of this piece (or 0). Returns false if undecided.
function lift_segment!(U, st::LiftState, va::Acb, vb::Acb, skip_a::Int, skip_b::Int, depth::Int)
    ua = U[end]
    ub = nextroot(ua, vb)
    ok = ub !== nothing
    if ok
        for (k, u) in enumerate(st.marks)
            (k == skip_a || k == skip_b || iszero(u)) && continue   # u = 0 is never inside (see writeup)
            if lens(u, ua, ub, va, vb) !== :no
                ok = false
                break
            end
        end
    end
    if ok
        push!(U, ub)
        return true
    end
    depth >= st.maxdepth && return false
    st.refinements += 1
    vm = (va + vb) / 2
    lift_segment!(U, st, va, vm, skip_a, 0, depth + 1) || return false
    return lift_segment!(U, st, vm, vb, 0, skip_b, depth + 1)
end

#---------------------------------------------------------------------------
# words in the free group on the legs: letters (leg, ±1)

function reduce_word(w::Vector{Tuple{Int,Int}})
    out = Tuple{Int,Int}[]
    for x in w
        if !isempty(out) && out[end][1] == x[1] && out[end][2] == -x[2]
            pop!(out)
        else
            push!(out, x)
        end
    end
    return out
end
inverse(w) = [(k, -s) for (k, s) in reverse(w)]

# crossings of the loop segment [a,b] with the cuts, in order along the segment
function crossings!(word, a::Acb, b::Acb, cuts::Vector{Cut}, margin)
    box = bbox(a, b, margin)
    hits = Tuple{Float64,Arb,Int,Int}[]
    for c in cuts
        disjoint(box, c.box) && continue
        r = seg_relation(a, b, c.a, c.b)
        r === :no && continue
        r === :unknown && return false
        e = c.b - c.a
        t = cross(c.a - a, e) / cross(b - a, e)
        s = sgn(cross(e, b - a))
        s == 0 && return false
        push!(hits, (Float64(Arblib.midref(t)), t, c.leg, s))
    end
    sort!(hits; by=first)
    for i in 2:length(hits)
        # the order of two crossings matters unless they are the same letter
        if Arblib.overlaps(hits[i-1][2], hits[i][2]) && (hits[i-1][3], hits[i-1][4]) != (hits[i][3], hits[i][4])
            return false
        end
    end
    append!(word, [(h[3], h[4]) for h in hits])
    return true
end

#---------------------------------------------------------------------------

"""
    certify_identity(θ, S, c̃, E; prec, maxdepth=40, debug=false, lift_out=nothing)

Try to prove that the center c₀ with |c₀ - c̃| ≤ E (assumed already certified to be the
center of a component of exact period n = period of θ, e.g. by `koebe_certify`) is the
parameter of the periodic angle θ, using the legs of the spider S. Returns an
[`IdentityResult`](@ref); `ok == false` claims nothing.

Diagnostics: `debug=true` prints the words; if `lift_out` is a vector, the midpoints of the
lifted legs σ(T) (z coordinates, shoulder → foot) are pushed onto it, and all legs are
lifted even if one of them fails the homotopy test.
"""
function certify_identity(θ::Rational, S::Spider, c̃::Complex, E::Real;
                          prec::Int=max(128, c̃ isa Complex{BigFloat} ? precision(real(c̃)) + 64 : 0),
                          maxdepth::Int=40, debug::Bool=false, lift_out=nothing)
    S.orbit.preperiod == 0 || return fail("θ is not periodic")
    S.orbit.items == Mandelbrot.orbit(Mandelbrot.double, θ).items || return fail("the spider is not a $θ-spider")
    n = length(S.legs)
    n >= 2 || return fail("period 1")
    θs = S.orbit.items
    R = Mandelbrot.SPIDER_RADIUS
    ball(x::Real) = Arb(x; prec=prec)
    cpt(z::Complex) = Acb(real(z), imag(z); prec=prec)

    # c₀ ∈ C (a square of half-side E contains the disk of radius E)
    cb = setprecision(() -> Complex{BigFloat}(c̃), BigFloat, prec)
    C = Acb(Arblib.add_error!(ball(real(cb)), ball(BigFloat(E))),
            Arblib.add_error!(ball(imag(cb)), ball(BigFloat(E))); prec=prec)

    # feet of T: z_1 = 0, z_n = -2 exactly (c₀ is a center of exact period n), z_k = 2(f^k(0)/c - 1)
    Z = Vector{Acb}(undef, n)
    w = C
    for k in 1:n
        Z[k] = 2 * (w / C - 1)
        w = w^2 + C
    end
    Z[1] = Acb(0; prec=prec)
    Z[2] = 2 * C
    Z[n] = Acb(-2; prec=prec)
    λ = Z[2]

    # legs of T: shoulder -> foot, the foot replaced by z_k
    legs = [vcat([cpt(Complex{BigFloat}(x)) for x in S.legs[k][1:end-1]], [Z[k]]) for k in 1:n]
    maxrad = maximum(rad, reduce(vcat, legs))
    margin = 1e-9
    maxrad < 1e-12 || return fail("balls too wide for the prefilter ($maxrad)")

    # (1) T is a θ-spider
    for k in 1:n
        abs(mid(legs[k][1])) > R / 2 && abs(mid(legs[k][1])) < 2R || return fail("shoulder $k not near radius R")
        all(abs(mid(v)) < 2R for v in legs[k][2:end]) || return fail("leg $k leaves the disk of radius 2R")
    end
    cuts = Cut[]
    for k in 1:n
        L = legs[k]
        push!(cuts, Cut(k, 8 * L[1], L[1], bbox(8 * L[1], L[1], margin)))   # tail [s, ∞) up to 8s
        for i in 1:(length(L)-1)
            push!(cuts, Cut(k, L[i], L[i+1], bbox(L[i], L[i+1], margin)))
        end
    end
    # sweep over the boxes sorted by left edge, so only pairs whose x-ranges overlap are tested
    order = sortperm(cuts; by=c -> c.box.xlo)
    # (two nested loops: `break` in a `for a in A, b in B` loop would leave both)
    for (ii, i) in enumerate(order)
      for jj in (ii+1):length(order)
        A = cuts[i]; B = cuts[order[jj]]
        B.box.xlo > A.box.xhi && break
        disjoint(A.box, B.box) && continue
        if A.leg != B.leg
            seg_relation(A.a, A.b, B.a, B.b) === :no || return fail("legs $(A.leg) and $(B.leg) may meet")
        elseif A.b === B.a || B.b === A.a
            # consecutive segments of one leg: they may only share the common vertex
            P, Q, Rr = A.b === B.a ? (A.a, A.b, B.b) : (B.a, B.b, A.b)
            (sgn(cross(Q - P, Rr - Q)) != 0 || sgn(dot(Q - P, Rr - Q)) == 1) ||
                return fail("leg $(A.leg) may fold back on itself")
        else
            seg_relation(A.a, A.b, B.a, B.b) === :no || return fail("leg $(A.leg) may not be simple")
        end
      end
    end
    # circular order at ∞: the tails of T meet the circle |z| = 4R (radially) in the cyclic
    # order of the angles θ_k
    twopi = 2 * Arb(π; prec=prec)
    α = Vector{Arb}(undef, n)
    for k in 1:n
        a = Arb(0; prec=prec); Arblib.arg!(a, legs[k][1]); α[k] = a
    end
    same_cyclic_order(α, [BigFloat(x) for x in θs], twopi) ||
        return fail("tails of T not in the circular order of the angles")

    # (2) the new feet: z̃_j is the preimage of z_{j+1} in the sector given by K(θ)_j
    leg1 = filter(c -> c.leg == 1, cuts)
    Asym = KneadingSymbol{4}("A")
    for j in 1:(n-1)
        b = Z[j+1]
        if j + 1 == 2
            r = Acb(1; prec=prec); parity = 0
        else
            o = Acb(0; prec=prec)
            # the segment [λ, b] must miss 0: 0 not on its line, or outside its ends
            (sgn(cross(b - λ, o - λ)) != 0 || sgn(dot(o - λ, b - λ)) == -1 ||
             sgn(dot(o - b, λ - b)) == -1) || return fail("segment [z_2, z_$(j+1)] may meet 0")
            parity = 0
            for c in leg1
                rel = seg_relation(λ, b, c.a, c.b)
                rel === :unknown && return fail("crossing of [z_2, z_$(j+1)] with leg 1 undecided")
                parity += rel === :yes
            end
            r = sqrt(b / λ)
            sgn(real(r)) == 1 || return fail("principal root for foot $j undecided")
        end
        inA = iseven(parity)
        K = S.kneading_sequence[j]
        K == Asym || K == KneadingSymbol{4}("B") || return fail("unexpected kneading symbol at $j")
        u = ((K == Asym) == inA) ? r : -r
        Arblib.overlaps(2 * (-u - 1), Z[j]) && return fail("new foot $j is not certainly z_$j")
        Arblib.overlaps(2 * (u - 1), Z[j]) || return fail("new foot $j is not z_$j")
    end

    # (3) lift the legs. The non-critical legs are lifted from their feet. The lift of the
    # tail of leg σ(j) points in direction 2πθ_j + ψ for a common ψ (mod π); ψ is read off
    # from new leg 1 and the critical leg is the lift of leg 1 whose tail points near
    # 2πθ_n + ψ (the circular order at ∞; this is the ∗₁/∗₂ rule of HS).
    st = LiftState([1 + z / 2 for z in Z], 0, maxdepth)
    lifted = Vector{Vector{Acb}}(undef, n)
    for j in 1:(n-1)
        L = legs[j+1]
        V = [x / λ for x in L]
        m = length(L)
        U = Acb[st.marks[j]]
        ok = lift_segment!(U, st, V[m], V[m-1], j, 0, 0)
        for k in (m-1):-1:2
            ok && (ok = lift_segment!(U, st, V[k], V[k-1], 0, 0, 0))
        end
        ok || return fail("lift of leg $(j+1) (new leg $j) undecided", st.refinements)
        lifted[j] = reverse!(U)
    end
    # The 2n lifted tail directions are ±√(s_k/λ) (s_k the shoulders of T). Near ∞, p_λ acts
    # like a degree-2 covering of the circle, so their cyclic order must be that of the
    # 2n angles θ_j, θ_j + 1/2 (j = 1..n), where the chosen lift of tail j+1 is θ_j and the
    # other one θ_j + 1/2. Exactly one choice of the lift of tail 1 (θ_n) can match.
    function lifted_order_ok(ucrit)
        dirs = Acb[]; ideal = BigFloat[]
        for j in 1:n
            u = j < n ? lifted[j][1] : ucrit
            append!(dirs, [u, -u])
            append!(ideal, [BigFloat(θs[j]), BigFloat(mod(θs[j] + 1//2, 1))])
        end
        args = map(dirs) do u
            a = Arb(0; prec=prec); Arblib.arg!(a, u); a
        end
        return same_cyclic_order(args, ideal, twopi)
    end
    let L = legs[1], V = [x / λ for x in L], m = length(L)
        u0 = rootof(V[1])
        okp, okm = lifted_order_ok(u0), lifted_order_ok(-u0)
        okp == okm && return fail("circular order of the lifted tails: $(okp ? "both" : "neither") lift of leg 1 fits", st.refinements)
        U = Acb[okp ? u0 : -u0]
        for k in 1:(m-2)
            lift_segment!(U, st, V[k], V[k+1], 0, 0, 0) ||
                return fail("lift of leg 1 (critical leg) undecided", st.refinements)
        end
        push!(U, Acb(0; prec=prec))   # [v_{m-1}, 0] is radial, so its lift is the chord to u = 0
        lifted[n] = U
    end
    twists = Int[]
    failed = nothing
    for j in 1:n
        U = lifted[j]
        Γ = [2 * (u - 1) for u in U]      # back to the z coordinate, shoulder -> foot
        lift_out === nothing || push!(lift_out, [mid(g) for g in Γ])
        all(abs(mid(g)) < R for g in Γ) || return fail("lifted leg $j leaves the disk of radius R", st.refinements)

        # the loop: along leg j of T (left side) out to radius 4R, the arc at radius 4R to the
        # lifted tail, along the lifted leg to z_j, a small circle around z_j (letters x_j only).
        u0 = U[1]
        # point e1 where the lifted tail z = 2(t u0 - 1), t ≥ 1, meets |z| = 4R
        A2 = abs(u0)^2; B1 = real(u0)
        t = (B1 + sqrt(B1^2 - A2 * (1 - ball(2R)^2))) / A2   # |t u0 - 1| = 2R
        e1 = 2 * (t * u0 - 1)
        β = Arb(0; prec=prec); Arblib.arg!(β, e1)
        # rotation from α_j to β, any representative (full turns are absorbed by ⟨∂⟩)
        ρ = β - α[j]
        ρ -= twopi * round(Float64(Arblib.midref(ρ)) / (2π))
        sρ = sgn(ρ)
        sρ == 0 && return fail("direction of the arc at ∞ for leg $j undecided", st.refinements)
        word = Tuple{Int,Int}[]
        # the arc starts just counterclockwise of tail j; positions of the tails along it
        pos = Arb[]
        for k in 1:n
            φ = α[k] - α[j]
            φ -= twopi * floor(Float64(Arblib.midref(φ)) / (2π))
            if k == j
                φ = sρ > 0 ? twopi : Arb(0; prec=prec)
            else
                (sgn(φ) == 1 && sgn(twopi - φ) == 1) || return fail("tail order undecided", st.refinements)
            end
            push!(pos, sρ > 0 ? φ : (k == j ? φ : twopi - φ))
        end
        crossed = Tuple{Float64,Int}[]
        for k in 1:n
            d = abs(ρ) - pos[k]
            if k == j && sρ < 0
                push!(crossed, (0.0, k)); continue
            end
            s = sgn(d)
            s == 0 && return fail("arc end on a tail (leg $j)", st.refinements)
            s > 0 && push!(crossed, (Float64(Arblib.midref(pos[k])), k))
        end
        sort!(crossed; by=first)
        # with cuts oriented inwards, a counterclockwise crossing is the letter (k, -1)
        append!(word, [(k, -sρ) for (_, k) in crossed])
        debug && println("leg $j arc: ρ=", Float64(Arblib.midref(ρ)), " α_j=", Float64(Arblib.midref(α[j])), " β=", Float64(Arblib.midref(β)), " arc word ", word)
        # in along the lifted tail and the lifted leg, stopping at q near z_j
        pts = vcat([e1], Γ[1:end-1])
        # q: on the last chord, closer to z_j than any cut other than the last segment of leg j
        lastcut = cuts[findlast(c -> c.leg == j, cuts)]
        clear = minimum(dist_lower(Z[j], c.a, c.b) for c in cuts if c !== lastcut)
        clear > 0 || return fail("foot $j too close to another leg", st.refinements)
        debug && println("leg $j clear=$clear  nlegpts=$(length(legs[j]))  lastcut=", mid(lastcut.a), " -> ", mid(lastcut.b))
        P = Γ[end-1]
        dP = abs(mid(P - Z[j]))
        τ = min(1.0, 0.25 * clear / dP)
        q = Z[j] + ball(τ) * (P - Z[j])
        sgn(ball(clear / 2) - abs(q - Z[j])) == 1 || return fail("cannot place q near foot $j", st.refinements)
        push!(pts, q)
        for i in 1:(length(pts)-1)
            crossings!(word, pts[i], pts[i+1], cuts, margin) ||
                return fail("crossing of new leg $j with T undecided", st.refinements)
        end
        # compare with the loop around ∞: w ∈ ∂^b ⟨x_j⟩ for some b
        ∂ = Tuple{Int,Int}[]
        for k in sortperm([Float64(Arblib.midref(k == j ? twopi : mod2pi_arb(α[k] - α[j], twopi))) for k in 1:n])
            push!(∂, (k, -1))
        end
        wr = reduce_word(word)
        debug && println("leg $j word ", wr, "  raw ", word, "\n   path ", [mid(x) for x in pts])
        found = nothing
        Bmax = length(wr) ÷ n + 2
        for b in 0:Bmax, sgnb in (1, -1)
            b == 0 && sgnb == -1 && continue
            pw = sgnb > 0 ? reduce(vcat, fill(∂, b); init=Tuple{Int,Int}[]) :
                            reduce(vcat, fill(inverse(∂), b); init=Tuple{Int,Int}[])
            rest = reduce_word(vcat(inverse(pw), wr))
            if all(x -> x[1] == j, rest)
                found = sgnb * b; break
            end
        end
        if found === nothing
            lift_out === nothing && return fail("new leg $j is not homotopic to leg $j of T", st.refinements)
            failed = "new leg $j is not homotopic to leg $j of T"
            continue
        end
        push!(twists, found)
    end
    failed === nothing || return fail(failed, st.refinements)
    return IdentityResult(true, "certified", twists, st.refinements)
end

# do the points with arguments a (Arb, any branch) lie on the circle in the same cyclic order
# as the angles t (in turns, distinct)? Decided rigorously or answered false.
function same_cyclic_order(a::Vector{Arb}, t::Vector{BigFloat}, twopi::Arb)
    m = length(a)
    red = [x - twopi * floor(Float64(Arblib.midref(x)) / (2π)) for x in a]   # ≈ [0, 2π)
    pa = sortperm(red; by=x -> Float64(Arblib.midref(x)))
    for i in 1:m
        x, y = red[pa[i]], (i < m ? red[pa[i+1]] : red[pa[1]] + twopi)
        sgn(y - x) == 1 || return false
    end
    # (the true angles are red[i] mod 2π; all cyclic gaps are positive, so the cyclic order of
    # the points is that of pa whatever the exact values)
    pt = sortperm(t)
    k = findfirst(==(pa[1]), pt)
    return all(pa[i] == pt[mod1(k + i - 1, m)] for i in 1:m)
end

mod2pi_arb(φ::Arb, twopi::Arb) = φ - twopi * floor(Float64(Arblib.midref(φ)) / (2π))

end # module
