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

# Can the vertex b of the path a-b-c be removed? Replacing a-b-c by the segment a-c is an
# isotopy in the complement of the feet and of the other legs if the closed triangle (a, b, c)
# contains no foot and meets no other leg. The other legs do not meet a-b-c, so a leg that
# meets the triangle either has a vertex inside it or crosses the segment a-c.
function removable(a, b, c, feet, others)
    any(f -> intriangle(a, b, c, f), feet) && return false
    xlo, xhi = extrema((real(a), real(b), real(c)))
    ylo, yhi = extrema((imag(a), imag(b), imag(c)))
    inbox(z) = xlo <= real(z) <= xhi && ylo <= imag(z) <= yhi
    for leg in others
        for k in eachindex(leg)
            v = leg[k]
            inbox(v) && intriangle(a, b, c, v) && return false
            if k < length(leg)
                w = leg[k + 1]
                # cheap rejection: the segment v-w lies on one side of the bounding box
                (max(real(v), real(w)) < xlo || min(real(v), real(w)) > xhi ||
                 max(imag(v), imag(w)) < ylo || min(imag(v), imag(w)) > yhi) && continue
                test_intersection(v, w, a, c) && return false
            end
        end
    end
    return true
end

"""
    prune!(leg, feet, others = ())

Remove vertices of `leg` without changing its homotopy class relative to `feet`, and
without moving it across any of the legs in `others`, so that a spider whose legs are
disjoint stays a spider. The endpoints of `leg` are kept.
"""
function prune!(leg, feet, others = ())
    changed = true
    while changed
        changed = false
        k = 2
        while k < length(leg)
            if removable(leg[k - 1], leg[k], leg[k + 1], feet, others)
                deleteat!(leg, k)
                changed = true
            else
                k += 1
            end
        end
    end
    return leg
end

# Do the segments p-q and a-b cross at a single point interior to both?
function crosses_properly(p, q, a, b)
    s1 = signedarea(p, q, a); s2 = signedarea(p, q, b)
    s3 = signedarea(a, b, p); s4 = signedarea(a, b, q)
    return s1 * s2 < 0 && s3 * s4 < 0
end

# The point of the lifted arc u = √v, v ∈ [ua², ub²], halfway (in v) between ua and ub.
function arc_midpoint(ua, ub)
    um = sqrt((ua^2 + ub^2) / 2)
    return real(conj(ua) * um) < 0 || (iszero(ua) && real(conj(ub) * um) < 0) ? -um : um
end

"""
    separate!(legs; maxiter = 60)

`legs` are lifted legs in the coordinate u (consecutive points are lifts of the two ends of
one segment). The true lifts of disjoint legs are disjoint, but their chords can cross.
Wherever chords of two different legs cross, insert the midpoint of the lifted arc in both.
This does not change the homotopy class of a leg: the triangle it adds lies between the
chord and the arc, which the lift has already checked to contain no foot. Returns `true` if
the legs no longer cross.
"""
function separate!(legs; maxiter = 60)
    for _ in 1:maxiter
        marks = [falses(length(leg) - 1) for leg in legs]
        found = false
        for i in eachindex(legs), j in (i + 1):length(legs)
            Li, Lj = legs[i], legs[j]
            for s in 1:(length(Li) - 1)
                a, b = Li[s], Li[s + 1]
                xlo, xhi = minmax(real(a), real(b))
                ylo, yhi = minmax(imag(a), imag(b))
                for t in 1:(length(Lj) - 1)
                    p, q = Lj[t], Lj[t + 1]
                    (max(real(p), real(q)) < xlo || min(real(p), real(q)) > xhi ||
                     max(imag(p), imag(q)) < ylo || min(imag(p), imag(q)) > yhi) && continue
                    if crosses_properly(a, b, p, q)
                        marks[i][s] = true
                        marks[j][t] = true
                        found = true
                    end
                end
            end
        end
        found || return true
        for (leg, m) in zip(legs, marks)
            for s in reverse(findall(m))
                insert!(leg, s + 1, arc_midpoint(leg[s], leg[s + 1]))
            end
        end
    end
    return false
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
