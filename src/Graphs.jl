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

# The arms of a tree at each vertex: arms[v][nb] is the set of vertices reached from v through its
# neighbor nb, nb included. It is computed once per tree, so that `towards` is a lookup.
function armtable(graph::Dict{V}) where {V}
    return Dict{V, Dict{V, Set{V}}}(v => Dict{V, Set{V}}(nb => branch(graph, v, nb) for nb in graph[v]) for v in keys(graph))
end

# The vertices reached from v through its neighbor nb, nb included.
function branch(graph, v, nb)
    seen = Set([nb])
    stack = [nb]
    while !isempty(stack)
        for y in graph[pop!(stack)]
            if y != v && !(y in seen)
                push!(seen, y)
                push!(stack, y)
            end
        end
    end
    return seen
end

# The neighbor of v on the path from v to target.
function towards(arms, v, target)
    for (nb, beyond) in arms[v]
        target in beyond && return nb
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
