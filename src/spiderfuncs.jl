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
