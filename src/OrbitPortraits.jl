#=
Orbit portraits [Milnor_2000](@cite): the pattern of external rays landing on a periodic
orbit of a quadratic polynomial. For an orbit z_1 ↦ z_2 ↦ ⋯ ↦ z_p ↦ z_1, let A_j be the set
of angles of the rays landing at z_j. Then P = {A_1, …, A_p}. Doubling maps A_j onto A_{j+1},
so the portrait is the orbit of the set A_1 under doubling: a periodic `Sequence` of sets.
=#

"""
    OrbitPortrait(θ::Rational)
    OrbitPortrait(sets::Vector{<:Vector{<:Rational}})

The orbit portrait of a periodic orbit: the sets ``A_1, …, A_p`` of angles of the dynamic rays
landing at the points ``z_1 ↦ z_2 ↦ ⋯ ↦ z_p`` of the orbit [Milnor_2000](@cite).

Given a periodic angle ``θ``, return the portrait whose characteristic arc
(see [`characteristicarc`](@ref)) has ``θ`` as an endpoint. This is the portrait of the
parabolic orbit at the root of the hyperbolic component where the parameter ray of angle
``θ`` lands, and of the repelling orbit for every parameter in its wake
([Milnor_2000](@cite), Theorem 1.2). The angle ``θ = 0`` gives the zero portrait `{{0}}`.

Given the sets, check that they form a formal orbit portrait ([Milnor_2000](@cite),
Lemma 2.3).

Each ``A_j`` is stored sorted. ``A_1`` is the set with the characteristic arc, and
``A_{j+1}`` is the image of ``A_j`` under doubling. Index a portrait with `P[j]` (indices are
taken modulo the period). `P.period`, `P.valence` and `P.rayperiod` give the period ``p``,
the number ``v`` of rays at each point, and the common period ``rp`` of the angles.

# Examples
```jldoctest
julia> OrbitPortrait(3//7)
{{3//7, 4//7}, {1//7, 6//7}, {2//7, 5//7}}

julia> OrbitPortrait(1//7)
{{1//7, 2//7, 4//7}}

julia> P = OrbitPortrait(4//9); (P.period, P.valence, P.rayperiod)
(3, 2, 6)
```

See also [`characteristicarc`](@ref), [`isprimitive`](@ref).
"""
struct OrbitPortrait{T <: Rational}
    sets::Sequence{Vector{T}}

    function OrbitPortrait{T}(sets::Vector{Vector{T}}) where {T <: Rational}
        sets = [sort(A) for A in sets]
        isempty(sets) && throw(ArgumentError("an orbit portrait needs at least one set"))
        P = orbit(double, first(sets))
        P.preperiod == 0 && P.period == length(sets) && Set(P.items) == Set(sets) ||
            throw(ArgumentError("the sets are not a cycle under doubling"))
        isformalportrait(P.items) || throw(ArgumentError("the sets are not a formal orbit portrait (Milnor, Lemma 2.3)"))
        # start at the set that holds the characteristic arc
        if length(first(sets)) >= 2
            j = characteristicindex(P.items)
            P = Sequence{Vector{T}}(circshift(P.items, 1 - j), 0)
        end
        return new{T}(P)
    end
end

OrbitPortrait(sets::Vector{Vector{T}}) where {T <: Rational} = OrbitPortrait{T}(sets)

function Base.getproperty(P::OrbitPortrait, sym::Symbol)
    if sym === :period
        return getfield(P, :sets).period
    elseif sym === :valence
        return length(first(getfield(P, :sets).items))
    elseif sym === :rayperiod
        return orbit(double, first(first(getfield(P, :sets).items))).period
    else
        return getfield(P, sym)
    end
end

Base.getindex(P::OrbitPortrait, j::Int) = P.sets[j]
Base.:(==)(P::OrbitPortrait, Q::OrbitPortrait) = P.sets == Q.sets
Base.hash(P::OrbitPortrait, h::UInt) = hash(:OrbitPortrait, hash(P.sets, h))

function Base.show(io::IO, P::OrbitPortrait)
    print(io, "{")
    join(io, ("{" * join(repr.(A), ", ") * "}" for A in P.sets.items), ", ")
    return print(io, "}")
end

# The complementary arcs of a sorted set A of angles, as (start, end) with end > start
# (the last arc wraps around through 0, so its end is A[1] + 1).
complementaryarcs(A) = [(A[k], k < length(A) ? A[k + 1] : A[1] + 1) for k in eachindex(A)]

# index of the complementary arc of the sorted set A that contains the angle t ∉ A
function arcindex(A, t)
    k = searchsortedlast(A, t)
    return k == 0 ? length(A) : k
end

# Milnor, Lemma 2.3 (4): A and B lie in disjoint subintervals of the circle
unlinked(A, B) = allequal(arcindex(A, t) for t in B)

# Milnor, Lemma 2.3: doubling permutes the sets cyclically (checked by the caller), maps
# each set bijectively onto the next preserving cyclic order, all angles are periodic with
# a common period, and the sets are pairwise unlinked.
function isformalportrait(sets)
    p = length(sets)
    allequal(length.(sets)) || return false
    all(A -> allunique(A) && all(t -> 0 <= t < 1, A), sets) || return false
    all(t -> orbit(double, t).preperiod == 0, first(sets)) || return false
    allequal(orbit(double, t).period for A in sets for t in A) || return false
    for j in 1:p
        A, B = sets[j], sets[mod1(j + 1, p)]
        images = doubling.(A)
        sort(images) == B || return false
        # the images, in the cyclic order of A, are in cyclic order in B
        idx = [searchsortedfirst(B, t) for t in images]
        idx == circshift(1:length(B), 1 - idx[1]) || return false
    end
    return all(unlinked(sets[i], sets[j]) for i in 1:p for j in (i + 1):p)
end

# the set holding the shortest complementary arc (Milnor, Lemma 2.6)
function characteristicindex(sets)
    lengths = [minimum(b - a for (a, b) in complementaryarcs(A)) for A in sets]
    return argmin(lengths)
end

"""
    characteristicarc(P::OrbitPortrait)

The characteristic arc ``I_P = (θ_-, θ_+)`` of an orbit portrait of valence at least 2: its
shortest complementary arc ([Milnor_2000](@cite), Lemma 2.6). The parameter rays of angles
``θ_-`` and ``θ_+`` land at the root of the wake of ``P``. For the zero portrait `{{0}}`
it is `(0, 1)`.

# Examples
```jldoctest
julia> characteristicarc(OrbitPortrait(12//31))
(11//31, 12//31)
```
"""
function characteristicarc(P::OrbitPortrait)
    A = P[1]
    if length(A) == 1
        iszero(A[1]) && return (A[1], one(A[1]))
        throw(ArgumentError("a portrait of valence one other than {{0}} has no characteristic arc"))
    end
    a, b = argmin(x -> x[2] - x[1], complementaryarcs(A))
    return (a, b % 1)
end

"""
    isprimitive(P::OrbitPortrait)

Whether every ray landing on the orbit is fixed by the first return map, i.e. the ray period
equals the period ([Milnor_2000](@cite), Lemma 2.7). Otherwise the portrait is a satellite
portrait: its rays form a single cycle and are permuted with a rotation number.
"""
isprimitive(P::OrbitPortrait) = P.rayperiod == P.period

# The preimage of y under doubling in the sector A or B of the partition of the circle by
# θ/2 and (θ+1)/2 (the sector A contains θ), as used for kneading sequences.
function thetapreimage(theta, y, s::KneadingSymbol)
    inA = y > theta ? y / 2 : y / 2 + 1 // 2
    return s == KneadingSymbol{4}("A") ? inA : (inA + 1 // 2) % 1
end

# Periodic angles of the same period n as θ, other than θ, whose θ-itinerary agrees with the
# kneading sequence of θ except at the last symbol (where θ has ✱). In the primitive case the
# other endpoint of the characteristic arc is one of them: rays landing together have the
# same itinerary.
#
# Such an angle is a fixed point of G = g_{s_1} ∘ ⋯ ∘ g_{s_n}, where g_s is the inverse branch of
# doubling onto sector s. Each g_s is continuous with slope 1/2 except at θ, so G is affine
# with slope 2^-n (mod 1) on each arc between consecutive points of the orbit of θ (the
# points that G's partial compositions send to θ). On an arc containing the midpoint m,
# G(x) = c + x/2^n with c = G(m) - m/2^n, whose fixed point is x = c 2^n / (2^n - 1).
# Every candidate is checked directly, so imprecise arc bookkeeping cannot give a wrong answer.
function itinerarycompanions(theta::T) where {T <: Rational}
    K = KneadingSequence(theta)
    n = K.period
    B = Rational{BigInt}
    θ = B(theta)
    d = big(2)^n - 1
    pts = sort(B.(orbit(double, theta).items))
    mids = [k < length(pts) ? (pts[k] + pts[k + 1]) / 2 : ((pts[k] + pts[1] + 1) / 2) % 1 for k in eachindex(pts)]
    found = T[]
    for last in (KneadingSymbol{4}("A"), KneadingSymbol{4}("B")), m in mids
        s = [K.items[1:(n - 1)]; last]
        Gm = m
        for j in n:-1:1
            Gm = thetapreimage(θ, Gm, s[j])
        end
        c = mod(Gm - m / big(2)^n, 1)
        t = mod(c * big(2)^n / d, 1)
        (t == θ || !iszero(mod(d, denominator(t)))) && continue
        cand = T(t)
        (cand in found || orbit(double, cand).period != n) && continue
        thetaitinerary(theta, orbit(double, cand))[1:(n - 1)] == K[1:(n - 1)] && push!(found, cand)
    end
    return found
end

function OrbitPortrait(theta::T) where {T <: Rational}
    0 <= theta < 1 || throw(ArgumentError("the angle must be in [0, 1)"))
    iszero(theta) && return OrbitPortrait([[theta]])
    orb = orbit(double, theta)
    orb.preperiod == 0 || throw(ArgumentError("$theta is not periodic under doubling"))
    n = orb.period

    # candidates for A_1: {θ, θ'} (primitive), or {2^(kd) θ} for a proper divisor d of n
    # (satellite: the rays at z_1 form one cycle of the first return map)
    candidates = [sort([theta, t]) for t in itinerarycompanions(theta)]
    append!(candidates, [sort(orb.items[1:d:end]) for d in divisors(n) if d < n])

    found = OrbitPortrait{T}[]
    for A in candidates
        sets = orbit(double, A).items
        isformalportrait(sets) || continue
        P = OrbitPortrait{T}(sets)
        theta in characteristicarc(P) && !(P in found) && push!(found, P)
    end
    # the portrait is unique: its parabolic orbit lives at the landing point of the parameter ray
    length(found) == 1 || error("found $(length(found)) orbit portraits for $theta")
    return found[1]
end
