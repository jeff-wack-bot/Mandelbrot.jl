# Verbatim copy of the spider implementation released in jeffwack/Mandelbrot.jl v0.7.0
# (src/spidermap.jl + src/spiderfuncs.jl at 89411a5), wrapped in a module so it can be
# benchmarked side by side with the current implementation.
module Release07Spider

using Mandelbrot
using Mandelbrot: Sequence, KneadingSymbol, orbit, double, thetaitinerary, goestoidx
const partition = Mandelbrot.IterTools.partition

function signedarea(a, b, c)
    return imag(conj(a - b) * (a - c))
end

function onleft(a, b, c)
    area = signedarea(a, b, c)
    if iszero(area)
        #Edge case behavior to agree with IEEE sqrt
        σ(z) = iszero(imag(z)) ? (signbit(imag(z)) ? -1.0 : 1.0) : 0.0
        area = (real(b) - real(a)) * (σ(c) - σ(a)) - (σ(b) - σ(a)) * (real(c) - real(a))
    end
    return area >= 0
end

function crosscut(p, q)
    a = onleft(0.0 + 0.0im, 1.0 + 0.0im, p)
    b = onleft(0.0 + 0.0im, 1.0 + 0.0im, q)
    cut_splits_seg = (a != b)

    c = onleft(p, q, 0.0 + 0.0im)
    left_of_zero = (a == c)

    return cut_splits_seg && left_of_zero
end

function test_intersection(p, q, a, b)

    ab_splits_pq = onleft(a, b, p) != onleft(a, b, q)
    pq_splits_ab = onleft(p, q, a) != onleft(p, q, b)

    return ab_splits_pq && pq_splits_ab
end

function intersection_number(path, segment)
    num = 0
    for pathseg in partition(path, 2, 1)
        num += test_intersection(pathseg..., segment...)
    end
    return num
end

function intriangle(a, b, c, p)
    s = onleft(a, b, p)
    return s == onleft(b, c, p) && s == onleft(c, a, p)
end


function encloses(ua, ub, uf, va, vb, vf)
    if iszero(signedarea(va, vb, 0.0 + 0.0im))
        return false
    else
        #the foot lays in the triangle formed by the new segment and zero
        in_tri = intriangle(0.0 + 0.0im, ua, ub, uf)

        #the old segment splits the old foot from zero
        seg_splits = onleft(va, vb, vf) != onleft(va, vb, 0.0 + 0.0im)

        return in_tri && seg_splits
    end
end

function prune!(leg, feet)
    changed = true
    while changed
        changed = false
        k = 2
        while k < length(leg)
            if any(f -> intriangle(leg[k - 1], leg[k], leg[k + 1], f), feet)
                k += 1
            else
                deleteat!(leg, k)
                changed = true
            end
        end
    end
    return leg
end

function lift_segment!(out, va, vb, branch, feet, imgs, depth)
    if crosscut(va, vb)
        branch_b = branch * -1
    else
        branch_b = branch
    end

    ua = branch * sqrt(va)
    ub = branch_b * sqrt(vb)

    cross = any(k -> encloses(ua, ub, feet[k], va, vb, imgs[k]), eachindex(feet))

    if depth > 0 && cross
        vm = (va + vb) / 2
        branch_m = lift_segment!(out, va, vm, branch, feet, imgs, depth - 1)
        return lift_segment!(out, vm, vb, branch_m, feet, imgs, depth - 1)
    end
    push!(out, ub)
    return branch_b
end

function lift_leg(path, branch, feet, imgs; depth = 12)
    out = [branch * sqrt(path[1])]
    for k in 1:(length(path) - 1)
        branch = lift_segment!(out, path[k], path[k + 1], branch, feet, imgs, depth)
    end
    return out
end

function path_sqrt(path::Vector{ComplexF64})
    branch = 1
    newpath = [sqrt(path[1])]
    for segment in partition(path, 2, 1)
        if crosscut(segment[1], segment[2])
            branch *= -1
        end
        append!(newpath, branch * sqrt(segment[2]))
    end
    return newpath
end

struct Spider
    angle::Rational
    orbit::Sequence
    kneading_sequence::Sequence{KneadingSymbol{4}}
    legs::Vector{Vector{ComplexF64}}
end

function Base.show(io::IO, S::Spider)
    npoints = sum([length(leg) for leg in S.legs])
    return println("A " * repr(S.angle) * "-spider with kneading sequence " * repr(S.kneading_sequence) * " and " * repr(npoints) * " points.")
end

function standardspider(theta)
    orb = orbit(double, theta)
    K = thetaitinerary(theta, orb) #the kneading sequence is calculated like so to avoid recalculating the orbit of theta
    legs = standardlegs(orb)
    return Spider(theta, orb, K, legs)
end

function standardlegs(orbit::Sequence)
    r = collect(LinRange(1, 100, 10))  #NOTE - it may be better to keep this as a 'linrange' but I don't understand what that means
    legs = Vector{ComplexF64}[]
    for theta in orbit.items
        push!(legs, (cos(theta * 2 * pi) + 1.0im * sin(theta * 2 * pi)) .* r)
    end
    legs[1] = legs[1] .- legs[1][1]

    return legs
end

function stats(legs::Vector{Vector{ComplexF64}})
    println("~~~~~~~~~~~~~~~~~~~~")
    λ = legs[2][1]
    println(λ / 2)
    points = sum(length.(legs))
    println(points)
    radius = sqrt(abs2(legs[1][end]))
    return println(radius)
end

function spidermap(S::Spider; R = 1.0e6)
    λ = S.legs[2][1] #the parameter of our polynomial map z -> λ(1+z/2)^2

    legs = [leg ./ λ for leg in S.legs]
    feet = [leg[1] for leg in legs]
    #now z2 is at 1, z1 is still at 0

    #Computing the new feet
    n = length(S.orbit.items)
    newfeet = Vector{ComplexF64}(undef, n)

    branches = ones(Int, n)

    #w_1
    newfeet[1] = 1

    sourceidxs = goestoidx(S.orbit)
    critical = S.orbit.preperiod == 0 ? n : 0
    for ii in 2:n
        if ii == critical
            newfeet[ii] = 0.0 + 0.0im
            continue
        end
        source_foot = feet[sourceidxs[ii]]
        num = intersection_number(legs[1], (1.0 + 0.0im, source_foot))
        sg = (-1)^(num - S.kneading_sequence[ii].value + 1)
        branches[ii] = sg
        newfeet[ii] = sg * sqrt(source_foot)
    end

    #Lifting the legs
    newLegs = Vector{Vector{ComplexF64}}(undef, n)
    for ii in 1:n
        path = legs[sourceidxs[ii]]

        others = [k for k in 1:n if k != ii]

        imgs = feet[sourceidxs][others]
        obs = newfeet[others]

        if ii == critical
            probe = lift_leg(path[2:end], 1, ComplexF64[], ComplexF64[])[end]
            probeisstar1 = onleft(0.0 + 0.0im, newLegs[1][end], probe)
            wantstar1 = S.kneading_sequence[ii] == KneadingSymbol{4}("*₁")
            if probeisstar1 == wantstar1
                branch = 1
            else
                branch = -1
            end
            newLegs[ii] = [0.0 + 0.0im; lift_leg(path[2:end], branch, obs, imgs)]
        else
            newLegs[ii] = lift_leg(path, branches[ii], obs, imgs)
        end
    end

    for ii in 1:n
        others = [k for k in 1:n if k != ii]
        obs = newfeet[others]
        prune!(newLegs[ii], obs)
    end

    for leg in newLegs
        leg .+= (-1.0 + 0.0im)
        leg .*= (2.0 + 0.0im)
        push!(leg, R * leg[end] / abs(leg[end]))
    end

    return Spider(S.angle, S.orbit, S.kneading_sequence, newLegs)
end

function spideriterates(S0::Spider, n_iter::Int)
    list = [S0]

    for i in 1:n_iter
        push!(list, spidermap(list[end]))
    end
    return list
end

"""
    parameter(S0::Spider, max_iter::Int; rtol = 8eps())
    parameter(theta::Rational, max_iter::Int; rtol = 8eps())

For a given external angle θ, iteratively apply the spider map described in 
[Hubbard_Schleicher_1995](@cite) and return the critical value c.

When θ is periodic, c is the center of the corresponding hyperbolic component.

# Examples
```julia
julia> parameter(1//7, 1000)
-0.1225611668766532 + 0.7448617666197447im
```
"""
function parameter(S::Spider, max_iter::Int; rtol::Real = 8 * eps())
    c_last = S.legs[2][1] / 2
    for ii in 1:max_iter
        S = spidermap(S)
        c = S.legs[2][1] / 2
        if abs(c - c_last) <= rtol * max(1, abs(c))
            return c
        end
        c_last = c
    end
    @warn "The spider algorithm did not converge in $max_iter iterations; returning the last iterate." S.angle rtol
    return S.legs[2][1] / 2
end

function parameter(theta::Rational, max_iter::Int; kwargs...)
    return parameter(standardspider(theta), max_iter; kwargs...)
end

end # module
