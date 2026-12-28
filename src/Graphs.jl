#implement adj and you should be able to use all these functions?
abstract type Graph end

function Base.getindex(G::Graph, idx)
    return G.adj[idx]
end

function vertices(G::Graph)
    return Set(keys(G.adj))
end

Base.show(io::IO, G::Graph) = display(G.adj)

function adjlist(graph)
    #first, assign an index to each point
    nodes = collect(keys(graph))
    E = Vector{Int}[]
    for node in nodes
        g = []
        for neighbor in graph[node]
            push!(g, findone(x -> x == neighbor, nodes))
        end
        push!(E, g)
    end
    return (E, nodes)
end

# The connected component of the graph containing start.
function component(graph::Dict, start)
    C = Set{eltype(keys(graph))}([start])
    activenodes = [start]
    while !isempty(activenodes)
        newactivenodes = eltype(activenodes)[]
        for node in activenodes
            for neighbor in graph[node]
                if !(neighbor in C)
                    push!(C, neighbor)
                    push!(newactivenodes, neighbor)
                end
            end
        end
        activenodes = newactivenodes
    end
    return Pair(start, C)
end

function addto(graph, node, new)
    G = deepcopy(graph)
    push!(G[node], new)
    push!(G, Pair(new, Set([node])))
    return G
end

function addbetween(graph, A, B, new)
    G = deepcopy(graph)
    if !(B in G[A])
        error("A and B are not adjacent")
    end
    push!(G, Pair(new, Set([A, B])))
    push!(G[A], new)
    push!(G[B], new)
    delete!(G[A], B)
    delete!(G[B], A)
    return G
end

# The graph without `node`. The neighbor lists are new, the vertices are shared (they are never
# mutated), so this costs one pass over the graph instead of a deepcopy of every vertex.
function removenode(graph::Dict, node)
    return Dict(v => filter(!=(node), neighbors) for (v, neighbors) in graph if v != node)
end

# The arms of a tree at `removed`: the connected components of the graph with that vertex removed,
# keyed by the neighbor of `removed` in each.
function globalarms(graph::Dict, removed)
    cutgraph = removenode(graph, removed)
    return Dict(component(cutgraph, neighbor) for neighbor in graph[removed])
end

# globalarms at every vertex, computed once per tree, so that `towards` is a lookup.
armtable(graph::Dict) = Dict(v => globalarms(graph, v) for v in keys(graph))

# The neighbor of v on the path from v to target.
function towards(arms, v, target)
    for (neighbor, beyond) in arms[v]
        target in beyond && return neighbor
    end
    return error("$target is not in the tree, or it is $v")
end

"""
    leafvertices(H)

Return the set of vertices with exactly one neighbor.

See also [`edgevertices`](@ref), [`branchvertices`](@ref).
"""
function leafvertices(G::Graph)
    return Set(v for v in keys(G.adj) if length(G.adj[v]) == 1)
end

"""
    edgevertices(H)

Return the set of vertices with exactly two neighbors.

See also [`leafvertices`](@ref), [`branchvertices`](@ref).
"""
function edgevertices(G::Graph)
    return Set(v for v in keys(G.adj) if length(G.adj[v]) == 2)
end

"""
    branchvertices(H)

Return the set of vertices with 3 or more neighbors.

See also [`leafvertices`](@ref), [`edgevertices`](@ref).
"""
function branchvertices(G::Graph)
    return Set(v for v in keys(G.adj) if length(G.adj[v]) >= 3)
end

function edgeset(graph::Dict)
    return Set(vcat([[Set([key, value]) for value in graph[key]] for key in keys(graph)]...))
end
