"""
    OrientedHubbardTree(AIA::AngledInternalAddress)
    OrientedHubbardTree(θ::Rational)

A combinatorial Hubbard tree with cyclic order at each vertex. 
It can be constructed from an `AngledInternalAddress`
or a `Rational` angle, and it can be used to construct an `EmbeddedHubbardTree`.
Only periodic ``θ`` is supported.

See also [`HubbardTree`](@ref), [`EmbeddedHubbardTree`](@ref).
"""
struct OrientedHubbardTree <: AbstractHubbardTree
    adj::Dict{Sequence, Vector{Sequence}}
    criticalpoint::Sequence{KneadingSymbol{3}}
    boundary::Vector{Sequence{KneadingSymbol{3}}}
    onezero::Dict{Sequence{KneadingSymbol{3}}, Union{Nothing, Digit{2}}}
end

function forwardimages(htree)
    return Dict([Pair(key, [shift(key)]) for key in keys(htree)])
end

function preimages(htree)
    fimages = forwardimages(htree)
    return Dict([Pair(key, filter(x -> key in fimages[x], keys(htree))) for key in keys(htree)])
end

function forwardorbit(htree, start)
    return component(forwardimages(htree), start)
end

function grandorbit(htree, start)
    dynamicadjacency = mergewith(append!, forwardimages(htree), preimages(htree))
    p = component(dynamicadjacency, start)
    return Set(push!(p.second, p.first))
end

#Should be used to plot tree dynamics?
function dynamiccomponents(htree)
    return Set([grandorbit(htree, x) for x in keys(htree)])
end

# Then there are a unique point z ∈ {zk}n k=1 and two different components of T ∖ {z}
# such that the critical value is contained in one component and 0 and all other points
# zk not equal to z are in the other one
function ischaracteristic(htree, periodicpoint)

    glarms = globalarms(htree.adj, periodicpoint)

    if length(collect(keys(glarms))) < 3
        return false
    end

    forbit = forwardorbit(htree.adj, periodicpoint)[2]

    zero = htree.criticalpoint

    won = shift(zero)

    zarm = neighbortowards(htree.adj, periodicpoint, zero)

    for point in forbit
        if point != periodicpoint && !(point in glarms[zarm])
            return false
        end
    end

    if won in glarms[zarm]
        return false
    end

    return true

end


#This checks too many points with ischaracteristic.
#The orbits of the tree should be divided up first,
#then one characteristic point is found for each orbit
"""
    characteristicset(H)

Return the set of characteristic points of a Hubbard tree (TreesBook, Definition 4.2).

# Examples
```jldoctest
julia> characteristicset(HubbardTree(KneadingSequence(19//127)))
2-element Vector{KneadingSequence}:
 |A|
 |AAB|
```
"""
function characteristicset(H)
    nodes = collect(keys(H.adj))
    periodicnodes = filter(x -> x.preperiod == 0, nodes)
    C = Sequence{KneadingSymbol{3}}[]
    for node in periodicnodes
        if ischaracteristic(H, node)
            push!(C, node)
        end
    end
    #before returning this vector we must put it in order from 0 to the critical point.
    #This will result later in the correct numerators being matched up with the correct characteristic points
    #There should be a single element of C which is between 0 and all the other elements
    zero = H.criticalpoint
    crit_value = shift(zero)
    path = nodepath(H, zero, crit_value)
    D = KneadingSequence[]
    for node in path
        if node in C
            push!(D, node)
        end
    end

    return D
end

function characteristicorbits(H)
    P = preimages(H.adj)
    return [Pair(c, Dict([Pair(x, P[x]) for x in component(P, c)[2]])) for c in characteristicset(H)]
end

function OrientedHubbardTree(AIA::AngledInternalAddress)
    #Construct the unoriented Hubbard tree from the internal address ignoring the angles
    H = HubbardTree(InternalAddress(AIA.addr))

    #Find the boundary between the '0' region and the '1' region as the path between the beta fixed point and its preimage
    (H, boundary) = addboundary(H)

    #Filter the angles for those describing the characteristic points
    charangles = filter(x -> denominator(x) != 2, AIA.angles)

    #create empty oriented tree.
    orientedH = Dict{KneadingSequence, Vector{KneadingSequence}}()

    charorbits = characteristicorbits(H)
    for (node, ang) in zip(charorbits, charangles)
        merge!(orientedH, orientpreimages(H.adj, node[2], orientcharacteristic(H, node[1], ang)))
    end

    #Deal with the critical orbit
    zero = H.criticalpoint
    for node in orbit(shift, zero).items
        push!(orientedH, Pair(node, collect(H.adj[node])))
    end

    mbeta = Sequence{KneadingSymbol{3}}(KneadingSymbol{3}[KneadingSymbol{3}("A"), KneadingSymbol{3}("B")], 1)
    #deal with beta orbit
    for node in orbit(shift, mbeta).items
        push!(orientedH, Pair(node, collect(H.adj[node])))
    end

    if orientedH[zero][1].items[1] == KneadingSymbol{3}("B")
        circshift!(orientedH[zero], 1)
    end

    OZ = labelonezero(orientedH, zero, boundary)

    return OrientedHubbardTree(orientedH, zero, boundary, OZ)

end

function OrientedHubbardTree(angle::Rational)
    return OrientedHubbardTree(AngledInternalAddress(angle))
end

function orientnode(H, source, target)

    sourcenode = source
    sourceneighbors = H[source]

    targetnode = target[1]
    targetneighbors = target[2]

    targetarms = globalarms(H, targetnode)
    orientedtargetarms = [push!(targetarms[arm], arm) for arm in targetneighbors]
    indexpairs = []

    for node in sourceneighbors
        image = shift(node)
        #find which arm of the target the image lays in
        armindex = findone(x -> image in x, orientedtargetarms)
        push!(indexpairs, Pair(node, armindex))
    end

    oriented = [keyvalue[1] for keyvalue in sort(indexpairs, by = x -> x[2])]

    return Pair(sourcenode, oriented)

end

# The arm at f^n(base) that contains the image of the arm at `base` towards its neighbor `nb`.
# The critical point is a vertex, so no edge contains it in its interior and f is injective on
# each edge: f maps the edge [base, nb] onto the path from f(base) to f(nb), and the image arm
# is the first step of that path.
function imagearm(H, base, nb, n)
    for _ in 1:n
        nb = neighbortowards(H, shift(base), shift(nb))
        base = shift(base)
    end
    return nb
end

# Orient the q arms at a characteristic point of period n. The first return map f^n permutes
# the arms cyclically with combinatorial rotation number num/q, the angle from the angled
# internal address (TreesBook Lemma 11.14). Starting from the arm containing the critical
# value c_1 at position 0, the arm f^(kn)(arm of c_1) is at position k*num mod q.
#
# The arms are followed under f^n directly. Critical orbit points cannot be used to name them:
# f^n rotates the arms only near the characteristic point, and an arm can contain the critical
# point further out, so c_{1+kn} need not lie in arm f^(kn)(arm of c_1). (An earlier version
# took the arms towards c_{1-n}, c_1, ..., c_{1+(q-2)n}; for 103//255, with period 8, n = 4 and
# q = 3, c_{1-4} = c_{1+4}, so two arms coincided and orientnode failed later.)
function orientcharacteristic(H, node, ang)
    num = numerator(ang)
    den = denominator(ang)
    q = length(globalarms(H.adj, node))
    n = node.period

    if den != q
        error("the denominator of the characteristic angle does not match the order of the branch point")
    end

    arm = neighbortowards(H.adj, node, shift(H.criticalpoint))
    indexpairs = Pair{typeof(arm), Int}[]
    for k in 0:(q - 1)
        push!(indexpairs, Pair(arm, mod1(k * num, q)))
        arm = imagearm(H.adj, node, arm, n)
    end
    allunique(first.(indexpairs)) || error("the first return map does not permute the arms at $node cyclically")
    oriented = [x[1] for x in sort(indexpairs, by = z -> z[2])]
    return Pair(node, oriented)
end

function orientpreimages(H, P, target)
    keyvaluepairs = Dict(target)
    activetargets = [target[1]]
    while !isempty(activetargets)
        newactivetargets = []
        for targ in activetargets
            for preim in P[targ]
                newkeyvalue = orientnode(H, preim, Pair(targ, keyvaluepairs[targ]))
                if !(preim in keys(keyvaluepairs))
                    push!(keyvaluepairs, newkeyvalue)
                    push!(newactivetargets, preim)
                end
            end
        end
        activetargets = newactivetargets
    end
    return keyvaluepairs
end

function addboundary(htree::HubbardTree)
    beta = Sequence{KneadingSymbol{3}}(KneadingSymbol{3}[KneadingSymbol{3}("B")], 0)
    mbeta = Sequence{KneadingSymbol{3}}(KneadingSymbol{3}[KneadingSymbol{3}("A"), KneadingSymbol{3}("B")], 1)
    H = extend(htree, beta)
    H = extend(H, mbeta)

    boundary = nodepath(H, beta, mbeta)

    return (H, boundary)
end

function labelonezero(htree, zero, boundary)

    #We now want to traverse the boundary, assigning 1s and 0s to the entire tree as we go.
    #We will give the symbols to the neighbors at each vertex, so that in place of the Vector{Sequence{Char}}, we have a Vector{Tuple{Sequence{Char},{Char}}}.
    #Heading to minus beta from beta, 0 is on the left and 1 is on the right.
    #As we head along, we have a boundary point behind us and a boundary point ahead of us.
    #The neighbors which are counterclockwise of the point behind and clockwise of the point ahead are in region 0
    OZ = Dict{KneadingSequence, Union{Nothing, Digit{2}}}([Pair(node, nothing) for node in boundary])

    lastnode = nothing

    for (ii, activenode) in enumerate(boundary[1:(end - 1)])
        #first we label all of the activenode's neighbors.
        #If any of them are not boundary points, we label that entire branch.
        #what is the next node?
        #It is the unique boundary point which is a neighbor of the current node and is not the last node.

        nextnode = boundary[ii + 1]
        idx = findone(x -> x == nextnode, htree[activenode])

        num_neighbors = length(htree[activenode])

        idx = mod1(idx + 1, num_neighbors)
        sym = Digit{2}(1)
        while htree[activenode][idx] != nextnode
            if htree[activenode][idx] == lastnode
                sym = Digit{2}(0)
            else
                push!(OZ, Pair(htree[activenode][idx], sym))
                #go down the rabbit hole
                keyvalue = component(removenode(htree, activenode), htree[activenode][idx])
                for child in push!(keyvalue[2], keyvalue[1])
                    push!(OZ, Pair(child, sym))
                end
            end
            idx = mod1(idx + 1, num_neighbors)
        end
        lastnode = activenode
        activenode = nextnode
    end

    return OZ
end

function anglesofbranch(OH, node)
    OZ = OH.onezero
    htree = OH.adj
    boundary = OH.boundary
    l = node.preperiod
    initialneighbors = collect(htree[node])
    if length(initialneighbors) < 3
        error("$node is not a branch point")
    end
    neighbors = copy(initialneighbors)
    angles = [Digit{2}[] for x in neighbors]
    visited = []
    while !((node, neighbors) in visited) || isempty(visited)
        push!(visited, (node, copy(neighbors)))
        if OZ[node] === nothing #We are on the boundary and need to use neighbor info
            for (ii, neighb) in enumerate(neighbors)
                if OZ[neighb] === nothing
                    #Are we before or after the node on the boundary?
                    nodeidx = findone(x -> x == node, boundary)
                    neighbidx = findone(x -> x == neighb, boundary)
                    if nodeidx > neighbidx
                        push!(angles[ii], Digit{2}(0))
                    else
                        push!(angles[ii], Digit{2}(1))
                    end
                else
                    push!(angles[ii], OZ[neighb])
                end
            end
        else #We are not on the boundary and need no neighbor info
            for angle in angles
                push!(angle, OZ[node])
            end
        end

        node = shift(node)
        for (ii, neighb) in enumerate(neighbors)
            neighbors[ii] = neighbortowards(htree, node, shift(neighb))
        end
    end
    thetas = [BinaryExpansion(digits, l) for digits in angles]
    return thetas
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
function criticalanglesof(OH::OrientedHubbardTree)
    OZ = OH.onezero
    H = OH.adj
    zero = OH.criticalpoint
    node = shift(zero)
    boundary = OH.boundary

    initialneighb = first(collect(H[node]))
    neighb = initialneighb
    angles = [Digit{2}[] for x in 1:2]
    visited = []
    while !(node in visited)
        push!(visited, node)
        if OZ[node] === nothing #We are on the boundary and need to use neighbor info
            for ii in 1:2
                if OZ[neighb] === nothing
                    #Are we before or after the node on the boundary?
                    nodeidx = findone(x -> x == node, boundary)
                    neighbidx = findone(x -> x == neighb, boundary)
                    if nodeidx > neighbidx
                        if ii == 1
                            push!(angles[ii], Digit{2}(0))
                        else
                            push!(angles[ii], Digit{2}(1))
                        end
                    else
                        if ii == 1
                            push!(angles[ii], Digit{2}(1))
                        else
                            push!(angles[ii], Digit{2}(0))
                        end
                    end
                else
                    push!(angles[ii], OZ[neighb])
                end
            end
        else #We are not on the boundary and need no neighbor info
            for angle in angles
                push!(angle, OZ[node])
            end
        end
        node = shift(node)
        neighb = neighbortowards(H, node, shift(neighb))
    end
    thetadigits = [BinaryExpansion(digits, node.preperiod) for digits in angles]
    return thetadigits
end

function angleclusters(H::OrientedHubbardTree)
    charset = characteristicset(H)
    allangles = allanglesof(H)
    anglegroups = [allangles[branch] for branch in charset]
    return anglegroups
end


function criticalanglesof(aia::AngledInternalAddress)
    OH = OrientedHubbardTree(aia)
    return criticalanglesof(OH)
end

function allanglesof(OH::OrientedHubbardTree)
    #first we do the critical orbit
    pairs = Dict()

    H = OH.adj
    boundary = OH.boundary
    zero = OH.criticalpoint
    seq = shift(zero)

    angles = criticalanglesof(OH)
    while !(seq in keys(pairs))
        push!(pairs, Pair(seq, angles))
        seq = shift(seq)
        angles = [shift(angle) for angle in angles]
    end

    #next we do the periodic orbits
    for c in characteristicset(OH)
        angles = anglesofbranch(OH, c)
        seq = c
        while !(seq in keys(pairs))
            push!(pairs, Pair(seq, angles))
            seq = shift(seq)
            angles = [shift(angle) for angle in angles]
        end
    end

    push!(pairs, Pair(Sequence{KneadingSymbol{3}}(KneadingSymbol{3}[KneadingSymbol{3}("B")], 0), [BinaryExpansion([Digit{2}(0)], 0)]))
    push!(pairs, Pair(Sequence{KneadingSymbol{3}}(KneadingSymbol{3}[KneadingSymbol{3}("A"), KneadingSymbol{3}("B")], 1), [BinaryExpansion([Digit{2}(1), Digit{2}(0)], 1)]))

    #last we do the preperiodic branch points. This is slow!
    for node in keys(H)
        if !(node in keys(pairs))
            push!(pairs, Pair(node, anglesofbranch(OH, node)))
        end
    end

    return pairs
end

function allanglesof(theta::Rational)
    OH = OrientedHubbardTree(theta)
    return allanglesof(OH)
end
