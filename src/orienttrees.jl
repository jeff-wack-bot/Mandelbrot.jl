# Oriented Hubbard trees and the external angles of their vertices.
#
# An angled internal address determines a Hubbard tree together with a cyclic order of the arms
# at every vertex (TreesBook, Section 11). The construction has three steps.
#
# 1. Orientation. At a characteristic point z of period n, the first return map f^n permutes
#    the arms of z cyclically, with the rotation number given by the angle of the address at its
#    entry n (TreesBook Lemma 11.14). That fixes the cyclic order at z. Every other branch point
#    is an iterated preimage of a characteristic point, and f is a local homeomorphism away from
#    the critical point, so the order at v is the order at f(v) pulled back. Vertices with at most
#    two arms need no order.
#
# 2. Regions. The rays of angles 0 and 1/2 land at β and -β. Together with the path [β, -β]
#    they cut the plane into the region of angles in (0, 1/2), digit 0, and the region of angles
#    in (1/2, 1), digit 1. Every vertex off the path lies in one of them.
#
# 3. Angles. A ray lands at a vertex v next to an arm, on its counterclockwise or clockwise side.
#    The first binary digit of its angle is the region of that access, and f maps it to an access
#    of f(v), so the angle is that digit followed by the angle of the image access. Following an
#    access forward until it repeats gives the periodic angles; every other angle is a preimage of
#    one already computed.
#
# The cyclic order at each vertex is stored as the order of its neighbors in `adj`, counterclockwise.

"""
    OrientedHubbardTree(AIA::AngledInternalAddress)
    OrientedHubbardTree(θ::Rational)
    OrientedHubbardTree(K::KneadingSequence, rotation)

A combinatorial Hubbard tree with cyclic order at each vertex.
It can be constructed from an `AngledInternalAddress`
or a `Rational` angle, and it can be used to construct an `EmbeddedHubbardTree`.
Only periodic ``θ`` is supported.

The third form takes the kneading sequence and a function `rotation`, where `rotation(n)` is the
rotation number of the first return map at the characteristic point of period ``n`` (the angle
of the angled internal address at its entry ``n``, TreesBook Lemma 11.14).

See also [`HubbardTree`](@ref), [`EmbeddedHubbardTree`](@ref).
"""
struct OrientedHubbardTree <: AbstractHubbardTree
    adj::Dict{KneadingSequence{2}, Vector{KneadingSequence{2}}}
    criticalpoint::KneadingSequence{2}
    boundary::Vector{KneadingSequence{2}}
    onezero::Dict{KneadingSequence{2}, Union{Nothing, Digit{2}}}
end

function OrientedHubbardTree(AIA::AngledInternalAddress)
    K = KneadingSequence(InternalAddress(AIA.addr))
    return OrientedHubbardTree(K, n -> angleatperiod(AIA, n))
end

function OrientedHubbardTree(angle::Rational)
    return OrientedHubbardTree(AngledInternalAddress(angle))
end

function OrientedHubbardTree(K::Sequence, rotation)
    H = addboundary(HubbardTree(K))
    arms = armtable(H.adj)
    zero = H.criticalpoint

    order = Dict{KneadingSequence{2}, Vector{KneadingSequence{2}}}()
    for z in characteristicset(H, arms)
        order[z] = orientcharacteristic(arms, z, shift(zero), rotation(z.period))
    end
    for v in keys(H.adj)
        orient!(order, H.adj, arms, v)
    end

    # c0 has at most two arms, so this does not change the cyclic order; BrotViz draws the tree
    # from c0 with the children in this order, and puts the arm on the A side first.
    if first(order[zero]).items[1] == KneadingSymbol{2}(2)
        circshift!(order[zero], 1)
    end

    boundary = pathbetween(arms, BETA, MINUSBETA)
    return OrientedHubbardTree(order, zero, boundary, labelregions(order, arms, boundary))
end

# The angle of the address at its entry n: the rotation number at the characteristic point of
# period n of the Hubbard tree.
function angleatperiod(AIA::AngledInternalAddress, n::Int)
    k = findfirst(==(n), AIA.addr)
    (k === nothing || k == length(AIA.addr)) && error("no angle at period $n in $AIA")
    return AIA.angles[k]
end

# β, the landing point of the ray of angle 0, and its other preimage -β.
const BETA = Sequence{KneadingSymbol{2}}([KneadingSymbol{2}(2)], 0)
const MINUSBETA = Sequence{KneadingSymbol{2}}([KneadingSymbol{2}(1), KneadingSymbol{2}(2)], 1)

addboundary(H::HubbardTree) = extend(extend(H, BETA), MINUSBETA)

# The vertices on the path from a to b, both included.
function pathbetween(arms, a, b)
    path = [a]
    while path[end] != b
        push!(path, towards(arms, path[end], b))
    end
    return path
end

"""
    characteristicset(H)

Return the characteristic points of a Hubbard tree (TreesBook, Definition 4.2), in order from
the critical point to the critical value.

# Examples
```jldoctest
julia> characteristicset(HubbardTree(KneadingSequence(19//127)))
2-element Vector{KneadingSequence{2}}:
 |A|
 |AAB|
```
"""
function characteristicset(H, arms = armtable(H.adj))
    zero = H.criticalpoint
    c1 = shift(zero)
    # A periodic branch point z is characteristic if its orbit lies in the arm of z towards c0
    # and c1 does not (TreesBook, Definition 4.2). Such a z separates c0 from c1.
    function ischaracteristic(z)
        (z.preperiod == 0 && length(arms[z]) >= 3) || return false
        zeroarm = arms[z][towards(arms, z, zero)]
        return !(c1 in zeroarm) && all(x -> x == z || x in zeroarm, orbit(shift, z).items)
    end
    return filter(ischaracteristic, pathbetween(arms, zero, c1))
end

# The arm at f^n(v) that contains the image of the arm at v towards its neighbor nb. The critical
# point is a vertex, so no edge contains it in its interior and f is injective on each edge: f maps
# the edge [v, nb] onto the path from f(v) to f(nb), and the image arm is the first step of that path.
function imagearm(arms, v, nb, n = 1)
    for _ in 1:n
        v, nb = shift(v), towards(arms, shift(v), shift(nb))
    end
    return nb
end

# The counterclockwise order of the q arms at a characteristic point z of period n. The first return
# map f^n permutes them cyclically with combinatorial rotation number p/q. Starting from the arm
# containing the critical value c1 at position q (≡ 0), the arm f^(kn)(arm of c1) is at position
# kp mod q. (Which arm comes first in the vector does not matter for the cyclic order, but BrotViz
# lays trees out in this order.)
#
# The arms are followed under f^n directly. Critical orbit points cannot be used to name them: f^n
# rotates the arms only near z, and an arm can contain the critical point further out, so c_{1+kn}
# need not lie in the arm f^(kn)(arm of c1). (An earlier version took the arms towards
# c_{1-n}, c_1, ..., c_{1+(q-2)n}; for 103//255, with period 8, n = 4 and q = 3, c_{1-4} = c_{1+4},
# so two arms coincided.)
function orientcharacteristic(arms, z, c1, rotation)
    q = length(arms[z])
    n = z.period
    denominator(rotation) == q || error("the rotation number $rotation at $z does not match its $q arms")

    order = Vector{KneadingSequence{2}}(undef, q)
    arm = towards(arms, z, c1)
    for k in 0:(q - 1)
        order[mod1(k * numerator(rotation), q)] = arm
        arm = imagearm(arms, z, arm, n)
    end
    allunique(order) || error("the first return map does not permute the arms at $z cyclically")
    return order
end

# The counterclockwise order of the neighbors of v, pulled back from the order at f(v): f is a local
# homeomorphism at every vertex with three or more arms (only c0 is critical, and it has at most two),
# so it preserves their cyclic order. The orbit of a periodic branch point reaches the characteristic
# point of its orbit, which is oriented first; a preperiodic branch point reaches a periodic one.
function orient!(order, adj, arms, v, visiting = Set{KneadingSequence{2}}())
    haskey(order, v) && return order[v]
    nbs = collect(adj[v])
    if length(nbs) >= 3
        v in visiting && error("the periodic orbit of $v has no characteristic point")
        push!(visiting, v)
        image = orient!(order, adj, arms, shift(v), visiting)
        sort!(nbs, by = nb -> findfirst(==(imagearm(arms, v, nb)), image))
    end
    return order[v] = nbs
end

# The region (digit 0 or 1) of each vertex off the boundary [β, -β], and `nothing` on it. Walking
# from β to -β, the rays of angles in (0, 1/2) are on the right. So at a boundary vertex with
# previous vertex `prev` and next vertex `next`, the arms counterclockwise from `next` to `prev` are
# on the left (region 1) and those from `prev` to `next` on the right (region 0); each arm carries
# its whole branch.
function labelregions(order, arms, boundary)
    onezero = Dict{KneadingSequence{2}, Union{Nothing, Digit{2}}}(v => nothing for v in boundary)
    for i in 2:(length(boundary) - 1)
        v, prev, next = boundary[i], boundary[i - 1], boundary[i + 1]
        nbs = order[v]
        k = findfirst(==(next), nbs)
        region = Digit{2}(1)
        for j in 1:(length(nbs) - 1)
            nb = nbs[mod1(k + j, length(nbs))]
            if nb == prev
                region = Digit{2}(0)
            else
                for x in arms[v][nb]
                    onezero[x] = region
                end
            end
        end
    end
    return onezero
end

# The data needed to compute the angles of the rays landing at the vertices of an oriented tree,
# and the angles computed so far. An access (v, nb, ccw) is where a ray lands at v next to the arm
# towards nb, on its counterclockwise side if ccw and on its clockwise side otherwise.
struct Accesses
    arms::Dict{KneadingSequence{2}, Dict{KneadingSequence{2}, Set{KneadingSequence{2}}}}  # armtable
    onezero::Dict{KneadingSequence{2}, Union{Nothing, Digit{2}}}
    position::Dict{KneadingSequence{2}, Int}
    angles::Dict{Tuple{KneadingSequence{2}, KneadingSequence{2}, Bool}, BinaryExpansion}
end

function Accesses(OH::OrientedHubbardTree)
    position = Dict(v => i for (i, v) in enumerate(OH.boundary))
    return Accesses(armtable(OH.adj), OH.onezero, position, Dict())
end

# The first binary digit of the angle of the ray at the access (v, nb, ccw): the region of v off the
# boundary, or the region of the arm towards nb if that arm leaves the boundary. For an arm along the
# boundary, the counterclockwise side of the arm back towards β is on the right (region 0) and the
# counterclockwise side of the arm towards -β on the left (region 1); the clockwise sides are opposite.
function accessdigit(A::Accesses, (v, nb, ccw))
    A.onezero[v] === nothing || return A.onezero[v]
    A.onezero[nb] === nothing || return A.onezero[nb]
    towardsbeta = A.position[nb] < A.position[v]
    return Digit{2}(towardsbeta == ccw ? 0 : 1)
end

# The access of f(v) that f maps the access (v, nb, ccw) to; f preserves orientation.
imageaccess(A::Accesses, (v, nb, ccw)) = (shift(v), imagearm(A.arms, v, nb), ccw)

# The binary expansion of the angle of the ray at an access. Follow the access forward, recording
# digits, until it reaches an access whose angle is known or repeats one met on the way. In the first
# case each angle on the way is a digit followed by the next angle; in the second the digits are the
# expansion, periodic from the repeated access on. All accesses met are remembered.
function accessangle!(A::Accesses, access)
    walk = typeof(access)[]
    digits = Digit{2}[]
    a = access
    while !haskey(A.angles, a) && !(a in walk)
        push!(walk, a)
        push!(digits, accessdigit(A, a))
        a = imageaccess(A, a)
    end
    if haskey(A.angles, a)
        angle = A.angles[a]
        for i in reverse(eachindex(walk))
            angle = A.angles[walk[i]] = prepend(angle, digits[i])
        end
    else
        angle = BinaryExpansion(digits, findfirst(==(a), walk) - 1)
        for w in walk
            A.angles[w] = angle
            angle = shift(angle)
        end
    end
    return A.angles[access]
end

"""
    criticalanglesof(H::OrientedHubbardTree)
    criticalanglesof(AIA::AngledInternalAddress)

Return the binary expansion of the two external angles of the critical value of
an OrientedHubbardTree (TreesBook, Algorithm 13.6).

# Examples
```jldoctest
julia> criticalanglesof(AngledInternalAddress(6//7))
2-element Vector{BinaryExpansion}:
 |101|
 |110|
```

See also [`AngledInternalAddress`](@ref), [`parameter`](@ref).
"""
criticalanglesof(OH::OrientedHubbardTree) = criticalanglesof(OH, Accesses(OH))

# The two rays land on either side of the arm of c1 towards c0. (c1 is an endpoint of the Hubbard
# tree, but β or -β can be attached beyond it, and f^p need not map that second arm to itself.)
function criticalanglesof(OH::OrientedHubbardTree, A::Accesses)
    zero = OH.criticalpoint
    c1 = shift(zero)
    nb = towards(A.arms, c1, zero)
    return [accessangle!(A, (c1, nb, true)), accessangle!(A, (c1, nb, false))]
end

function criticalanglesof(aia::AngledInternalAddress)
    return criticalanglesof(OrientedHubbardTree(aia))
end

# Angles of rays landing at each vertex. At a branch point, the ray at the access counterclockwise
# of each arm, in the order of the arms. (A gap between two arms can hold more than one ray: for
# 5//63, -α = B|A| has four rays but three arms in the tree. Then this is one of them.) The critical
# orbit has the images of the two rays at c1, β has the ray 0 and -β the ray 1/2.
function allanglesof(OH::OrientedHubbardTree)
    A = Accesses(OH)
    angles = Dict{KneadingSequence{2}, Vector{BinaryExpansion}}()

    v = shift(OH.criticalpoint)
    critical = criticalanglesof(OH, A)
    while !haskey(angles, v)
        angles[v] = critical
        v = shift(v)
        critical = shift.(critical)
    end

    angles[BETA] = [BinaryExpansion(0 // 1)]
    angles[MINUSBETA] = [BinaryExpansion(1 // 2)]

    for (v, nbs) in OH.adj
        haskey(angles, v) || (angles[v] = [accessangle!(A, (v, nb, true)) for nb in nbs])
    end
    return angles
end

function allanglesof(theta::Rational)
    return allanglesof(OrientedHubbardTree(theta))
end
