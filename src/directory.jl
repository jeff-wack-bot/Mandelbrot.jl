#=
The directory of the Mandelbrot set.

    locate(description)  ->  Location        (find a part of M from its description)
    identify(c)          ->  Identification  (say which part of M a parameter is in)

Descriptions: an external angle (exact `Rational`, periodic or preperiodic, or a lazily given
binary expansion of any angle), a finite or infinite angled internal address, or an internal
coordinate (an address together with a multiplier). Every answer says how much is proved:

- `certified`: existence and type of the object in the stated disk are proved in ball
  arithmetic (Koebe certificate for centers, Krawczyk's method for Misiurewicz points and
  points with given multiplier, escape for exterior points).
- `identity`: whether it is proved to be the object described (:certified, by the spider
  identity certificate), checked by an independent numerical computation (:verified, e.g.
  rays traced outwards from near the point give back the angle, or the dynamic ray lands at
  the critical value), or not checked (:unchecked).

Nothing that is only a heuristic is reported as certified.
=#

bitsfor(digits::Integer) = ceil(Int, digits * log2(10)) + 32

"""
    Location

The result of [`locate`](@ref).

- `kind`: `:center` (of a hyperbolic component), `:misiurewicz`, `:root` (of a component),
  `:interior` (a point given by its internal coordinate), `:approximate` (a limit of centers or
  a point on a ray, with an error estimate but no proof) or `:failed`.
- `c`, `radius`: the parameter lies within `radius` of `c` (proved if `certified`).
- `identity`: `:certified`, `:verified` or `:unchecked`; see the file header.
- `period`, `preperiod`: period of the component or of the critical cycle, and the preperiod
  of the critical point (Misiurewicz).
- `angles`: external angles of parameter rays known to land at the point (exact `Rational`s),
  or approximations (lazy binary expansions).
- `address`: the angled internal address (finite or infinite).
- `multiplier`: the multiplier of the cycle, for `:interior` and `:root`.
- `notes`: what was done and checked.
"""
mutable struct Location
    kind::Symbol
    c::Complex{BigFloat}
    radius::BigFloat
    certified::Bool
    identity::Symbol
    period::Int
    preperiod::Int
    angles::Vector{Any}
    address::Any
    multiplier::Any
    notes::Vector{String}
end

Location(kind; c = Complex{BigFloat}(NaN), radius = big(Inf), certified = false, identity = :unchecked,
         period = 0, preperiod = 0, angles = Any[], address = nothing, multiplier = nothing,
         notes = String[]) =
    Location(kind, Complex{BigFloat}(c), BigFloat(radius), certified, identity, period, preperiod,
             Any[angles...], address, multiplier, notes)

# as many significant digits as the radius r justifies (17 if r is unknown)
function _sig(x::BigFloat, r::BigFloat)
    iszero(x) && return "0"
    d = (isfinite(r) && r > 0) ? clamp(floor(Int, log10(abs(x) / r)) + 1, 1, 80) : 17
    (isfinite(r) && r > 0 && abs(x) < r) && return "0"
    return Printf.format(Printf.Format("%.$(d - 1)e"), x)
end
_fmt(c::Complex{BigFloat}, r::BigFloat) = _sig(real(c), r) * (imag(c) < 0 ? " - " : " + ") * _sig(abs(imag(c)), r) * "im"

function Base.show(io::IO, L::Location)
    print(io, "Location(:", L.kind)
    L.kind == :failed && return print(io, ", ", join(L.notes, "; "), ")")
    print(io, ")\n  c = ", _fmt(L.c, L.radius), "\n  |c - c_true| ≤ ", Float64(L.radius),
          L.certified ? " (certified)" : " (estimate, not proved)")
    L.period > 0 && print(io, "\n  ", L.kind == :misiurewicz ? "preperiod $(L.preperiod), cycle period $(L.period)" : "period $(L.period)")
    L.multiplier !== nothing && print(io, "\n  multiplier ", L.multiplier)
    isempty(L.angles) || print(io, "\n  external angles ", join(string.(L.angles), ", "))
    if L.address !== nothing
        s = sprint(show, L.address)
        print(io, "\n  address ", split(s, '\n')[end])
    end
    print(io, "\n  identity: ", L.identity)
    for n in L.notes
        print(io, "\n  · ", n)
    end
end

failed(why...) = Location(:failed; notes = [string(why...)])

#---------------------------------------------------------------------------
# external angles

"""
    locate(θ::Rational; digits=30)

For periodic θ, the center of the hyperbolic component whose root the parameter ray θ lands
at; for preperiodic θ, the Misiurewicz parameter where it lands (θ = 0 is the main cardioid).
The ray is traced inwards in BigFloat until Newton's method converges to a center of period p
close to the ray (or to the same Misiurewicz point from two depths); the result is then
certified in ball arithmetic and checked to be the right one (see [`Location`](@ref)).
`digits` is the number of significant decimal digits wanted.
"""
function locate(θ::Rational; digits::Int = 30, check::Bool = true, maxdepthfactor::Int = 24)
    θ = Rational{BigInt}(mod(θ, 1))
    iszero(θ) && return Location(:center; c = 0, radius = 0, certified = true, identity = :certified,
                                 period = 1, angles = [0 // 1], address = AngledInternalAddress([1], Rational[]),
                                 notes = ["the main cardioid (c = 0 exactly)"])
    l, k = angletype(θ)
    return l == 0 ? _locate_center(θ, k; digits, check, maxdepthfactor) :
                    _locate_misiurewicz(θ, l, k; digits, check, maxdepthfactor)
end

_smallint(θ::Rational) = denominator(θ) < big(2)^62 ? Rational{Int}(θ) : θ

function exactperiod_ok(c, p)
    z = zero(c)
    tol = sqrt(eps(real(typeof(c))))
    for d in 1:(p - 1)
        z = z^2 + c
        abs(z) < tol && return false
    end
    return true
end

function _locate_center(θ, p; digits, check, maxdepthfactor)
    prec = max(bitsfor(digits), 2p + 64)
    R = ParameterRay(θ; prec = prec)
    advance!(R, max(16, 2p))
    c = nothing
    while R.level <= maxdepthfactor * p + 64
        prec = max(prec, R.prec)
        cn, ok = nucleus(R.c, p; prec = prec)
        if ok && exactperiod_ok(cn, p)
            s = setprecision(() -> size_estimate(cn, p), BigFloat, prec)
            if abs(R.c - cn) < 16 * s
                c = cn
                break
            end
        end
        advance!(R, max(p, 8))
    end
    c === nothing && return failed("no center of period $p found along the ray $θ (depth $(R.level))")
    notes = ["ray traced to depth $(R.level), Newton's method for the nucleus"]
    # enough precision for the size of the component and the digits wanted
    s = setprecision(() -> size_estimate(c, p), BigFloat, prec)
    need = bitsfor(digits) + max(0, ceil(Int, -log2(Float64(max(s, big(2)^-100000))))) + 32
    if need > prec
        prec = need
        c, _ = nucleus(setprecision(() -> Complex{BigFloat}(c), BigFloat, prec), p; prec = prec)
    end
    kc = koebe_certify(c, p; prec = prec + 64)
    L = Location(:center; c = kc.ok ? kc.c : c, radius = kc.ok ? kc.err : s, certified = kc.ok,
                 period = p, angles = [_smallint(θ)], address = AngledInternalAddress(θ), notes = notes)
    push!(L.notes, kc.ok ? "Koebe certificate: attracting cycle of exact period $p, the center is within the radius" :
                           "Koebe certificate failed: $(kc.reason)")
    check && kc.ok && _check_center_identity!(L, θ, kc, prec)
    return L
end

function _check_center_identity!(L, θ, kc, prec)
    p = L.period
    # 1. the spider identity certificate (a proof) for moderate periods
    if p <= 48
        id = try
            certify_angle(_smallint(θ), kc)
        catch e
            nothing
        end
        if id !== nothing && id.ok
            L.identity = :certified
            push!(L.notes, "identity certified: the spider of θ is fixed by one step of the spider map at this center")
            return L
        end
    end
    # 2. rays traced outwards from near the root give back θ (independent of the inward trace)
    found = Ref(false)
    each_root_angle(L.c, p; prec = prec) do φ, agree
        φ == θ && (found[] = true)
        found[]
    end
    if found[]
        L.identity = :verified
        push!(L.notes, "identity verified: a parameter ray traced outwards from near the root has angle θ")
    else
        push!(L.notes, "identity not checked: no outward ray near the root reproduced θ")
    end
    return L
end

function _locate_misiurewicz(θ, l, k; digits, check, maxdepthfactor)
    q = l + 1
    prec = max(bitsfor(digits), 4(q + k) + 64)   # ~1 bit per level of the ray, depth 4(q + k)
    R = ParameterRay(θ; prec = prec)
    advance!(R, max(24, 4(q + k)))
    prev = nothing
    c = nothing
    tol = BigFloat(2)^(-prec ÷ 2)
    while R.level <= maxdepthfactor * (q + k) + 64
        prec = max(prec, R.prec)   # the ray raises its precision as it goes deeper
        cn, ok = misiurewicz(R.c, q, k; prec = prec)
        if ok && prev !== nothing && abs(cn - prev) <= tol * (1 + abs(cn))
            c = cn
            break
        end
        prev = ok ? cn : nothing
        advance!(R, max(k, 4))
    end
    c === nothing && return failed("Newton's method for the Misiurewicz point did not settle along the ray $θ (depth $(R.level))")
    t = setprecision(() -> criticalorbittype(c, q, k; tol = BigFloat(2)^(-prec ÷ 3)), BigFloat, prec)
    t === nothing && return failed("the point found has no critical orbit of type ($q, $k)")
    q2, k2 = t
    notes = ["ray traced to depth $(R.level), Newton's method for f^($q2+$k2)(0) = f^$q2(0)"]
    mc = certify_misiurewicz(c, q2, k2; prec = prec + 64)
    if mc.ok && mc.radius > BigFloat(10)^(-digits) * (1 + abs(c))
        # more precision: Newton again and re-certify
        prec2 = 2prec
        c2, _ = misiurewicz(setprecision(() -> Complex{BigFloat}(c), BigFloat, prec2), q2, k2; prec = prec2)
        mc2 = certify_misiurewicz(c2, q2, k2; prec = prec2 + 64)
        mc2.ok && (mc = mc2)
    end
    L = Location(:misiurewicz; c = mc.ok ? mc.c : c, radius = mc.ok ? mc.radius : tol, certified = mc.ok,
                 period = k2, preperiod = q2, angles = [_smallint(θ)], address = AngledInternalAddress(θ),
                 notes = notes)
    push!(L.notes, mc.ok ? "Krawczyk certificate: exactly one root in the disk, critical preperiod $q2 and cycle period $k2 exact" :
                           "certificate failed: $(mc.reason)")
    check && _check_misiurewicz_identity!(L, θ, prec)
    return L
end

# In the dynamical plane of a Misiurewicz parameter c the dynamic ray θ lands at the critical
# value c exactly when the parameter ray θ lands at c (Douady-Hubbard). Trace it and check that
# it gets closer to c, geometrically.
function _check_misiurewicz_identity!(L, θ, prec)
    q, k = L.preperiod, L.period
    D1 = 2 * (q + k) + 24
    D2 = D1 + 2 * angletype(θ)[2] + 16
    rprec = max(prec, 2 * D2 + 64)
    d1, d2 = try
        abs(dynamic_ray(L.c, θ, D1; prec = rprec) - L.c), abs(dynamic_ray(L.c, θ, D2; prec = rprec) - L.c)
    catch
        (big(Inf), big(Inf))
    end
    # the ray lands at c if it gets close to c and keeps getting closer (or is already at the
    # level of the working precision)
    if d2 < 1e-12 * (1 + abs(L.c)) || (d2 < d1 / 2 && d2 < 1e-6 * (1 + abs(L.c)))
        L.identity = :verified
        push!(L.notes, "identity verified: the dynamic ray θ of f_c lands at the critical value ($(Float64(d1)) at depth $D1, $(Float64(d2)) at depth $D2)")
        return L
    end
    # otherwise: rays traced outwards from points around c give back θ
    if θ in _misiurewicz_angles(L.c, q, k, prec)
        L.identity = :verified
        push!(L.notes, "identity verified: a parameter ray traced outwards from near c has angle θ")
    else
        push!(L.notes, "identity not checked: the dynamic ray did not clearly approach c ($(Float64(d1)) → $(Float64(d2))) and no outward ray gave θ")
    end
    return L
end

#---------------------------------------------------------------------------
# angled internal addresses

"""
    validate(A::AngledInternalAddress)

Throw an `ArgumentError` unless `A` is the angled internal address of a hyperbolic component:
the internal address must be admissible (TreesBook Lemma 5.4) and the k-th angle must have the
denominator that the address prescribes (any numerator coprime to it is realized).
"""
function validate(A::AngledInternalAddress)
    length(A.angles) == length(A.addr) - 1 || throw(ArgumentError("need one angle between consecutive entries"))
    A.addr[1] == 1 || throw(ArgumentError("an internal address starts with 1"))
    all(>(0), diff(A.addr)) || throw(ArgumentError("entries must increase"))
    length(A.addr) == 1 && return true
    IA = InternalAddress(A.addr)
    adm = admissible(IA)
    adm === true || throw(ArgumentError("the internal address $(A.addr) is not admissible (fails at $(adm[2]))"))
    q = denominators(IA)
    for (k, a) in enumerate(A.angles)
        denominator(a) == q[k] ||
            throw(ArgumentError("the angle after $(A.addr[k]) must have denominator $(q[k]), not $(denominator(a))"))
        0 < a < 1 || throw(ArgumentError("angles must lie in (0, 1)"))
    end
    return true
end

"""
    locate(A::AngledInternalAddress; digits=30)

The center of the hyperbolic component with angled internal address `A`: its two external
angles come from the oriented Hubbard tree (TreesBook Algorithm 13.6), then `locate(θ)`.
"""
function locate(A::AngledInternalAddress; digits::Int = 30, check::Bool = true)
    validate(A)
    length(A.addr) == 1 && return locate(0 // 1)
    θs = sort(Rational.(criticalanglesof(A)))
    AngledInternalAddress(θs[1]).angles == A.angles ||
        return failed("the Hubbard tree gave angles $θs whose address is not $A")
    L = locate(θs[1]; digits, check)
    L.angles = Any[_smallint(Rational{BigInt}(t)) for t in θs]
    L.address = A
    pushfirst!(L.notes, "external angles $(join(θs, " and ")) from the oriented Hubbard tree")
    return L
end

"""
    locate(A::InfiniteAngledInternalAddress; digits=30, terms=40, maxperiod=2^16)

The parameter with the infinite angled internal address `A`.

- If the kneading sequence of `A` is preperiodic (always when `A` comes from a preperiodic
  angle; for an address given by a rule, when its first symbols repeat — this is then a guess
  that is verified on the first `terms` entries) it is a Misiurewicz parameter: its external
  angles come exactly from its (finite) oriented Hubbard tree and `locate(θ)` finds it.
- Otherwise the parameter is the limit of the centers of the components W_n given by the
  truncations of `A` (the fibers of M are points, so the W_n shrink to it). Their centers are
  computed (satellite steps in multiplier coordinates, other steps from their external angles)
  and extrapolated with Aitken's Δ² method, until the extrapolated value is stable to `digits`,
  the period exceeds `maxperiod` or `maxtime` seconds have passed. The result is `:approximate`:
  the radius is an estimate, not a bound.
"""
function locate(A::InfiniteAngledInternalAddress; digits::Int = 30, terms::Int = 40, maxperiod::Int = 2^16,
                maxtime::Real = 120, check::Bool = true)
    K = A.kneading
    note = String[]
    if !(K isa Sequence)
        n = knownlength(K, 600)
        g = guessperiodic(prefix(K, n); minrepeats = 4)
        if g !== nothing && g.preperiod > 0
            try
                θs = Rational.(criticalanglesof(OrientedHubbardTree(g, m -> angleatperiod(A, m))))
                B = AngledInternalAddress(θs[1])
                if all(B[k] == A[k] for k in 1:terms)
                    K = g
                    push!(note, "the kneading sequence $(g) was guessed from $n symbols and the address checked on $terms entries")
                end
            catch e
                e isa NotDetermined || e isa ErrorException || rethrow()
            end
        end
    end
    if K isa Sequence && K.preperiod > 0
        OH = K === A.kneading ? OrientedHubbardTree(A) : OrientedHubbardTree(K, m -> angleatperiod(A, m))
        θs = sort(unique(Rational.(criticalanglesof(OH))))
        L = locate(θs[1]; digits, check)
        L.angles = Any[_smallint(Rational{BigInt}(t)) for t in θs]
        L.address = A
        pushfirst!(L.notes, "Misiurewicz: external angles $(join(θs, ", ")) from the oriented Hubbard tree of $(K)")
        append!(L.notes, note)
        return L
    end
    return _locate_limit(A; digits, maxperiod, maxtime)
end

issatellitestep(A, k) = A.addr[k + 1] == denominator(A.angles[k]) * A.addr[k]

function _locate_limit(A; digits, maxperiod, maxtime = 120)
    prec = bitsfor(digits) + 64
    t0 = time()
    cs = Complex{BigFloat}[]   # centers of W_2, W_3, …
    lastp = 0
    est = nothing; prevest = nothing; radius = big(Inf)
    n = 1
    stalled = 0
    while time() - t0 < maxtime
        n += 1
        p = try
            A.addr[n]
        catch e
            e isa NotDetermined || rethrow()
            stalled = n - 1     # the address does not continue (within the digits examined)
            break
        end
        p > maxperiod && break
        cn = nothing
        if !isempty(cs) && issatellitestep(A, n - 1)
            cn = _satellite_center(cs[end], lastp, A.angles[n - 1], p; prec)
            cn === nothing && (cn = _satellite_center(cs[end], lastp, A.angles[n - 1], p; prec = 2prec))
        end
        if cn === nothing
            L = locate(truncate(A, n); digits = digits, check = false)
            L.kind == :failed && break
            cn = L.c
        end
        push!(cs, cn); lastp = p
        # Aitken's Δ² extrapolation: nests of small copies shrink geometrically (by the
        # renormalization scaling), so c_n - c_∞ ≈ C r^n and three centers give c_∞
        if length(cs) >= 3
            d1 = cs[end - 1] - cs[end - 2]; d2 = cs[end] - cs[end - 1]
            prevest = est
            est = iszero(d2 - d1) ? cs[end] : cs[end] - d2^2 / (d2 - d1)
            if prevest !== nothing
                radius = 2 * abs(est - prevest)
                radius <= BigFloat(10)^(-digits) * (1 + abs(est)) && break
            end
        end
    end
    stalled > 0 && length(cs) < 3 && return failed("the address stops at entry $stalled")
    isempty(cs) && return failed("could not locate any truncation of the address")
    c = est === nothing ? cs[end] : est
    est === nothing && length(cs) >= 2 && (radius = 2 * abs(cs[end] - cs[end - 1]))
    return Location(:approximate; c = c, radius = radius, certified = false, identity = :unchecked,
                    period = 0, address = A,
                    notes = ["limit of the centers of the truncations W_n, $(length(cs)) of them, up to period $lastp",
                             "Aitken extrapolation of the last three centers; the radius is twice the change of the extrapolated value in the last step: an estimate, not a bound"])
end

# The center of the satellite of internal angle a of the component with center c0 and period s:
# go to the point of internal angle a (multiplier e^{2πia}), step outwards in multiplier
# coordinates (they continue past |ρ| = 1, into the satellite) and use Newton's method for the
# nucleus of period p = q s; accept it if it has exact period p and lies next to the
# attachment point.
function _satellite_center(c0, s, a, p; prec)
    setprecision(BigFloat, prec) do
        u = cispi(2 * BigFloat(a))
        ca, za, ok = interior_point(Complex{BigFloat}(c0), s, u; prec = prec)
        ok || return nothing
        J = jets(za, ca, s)
        det = (J.Fz - 1) * J.Fzc - J.Fc * J.Fzz
        dcdρ = (J.Fz - 1) / det           # from DG (dz, dc) = (0, dρ)
        q = p ÷ s
        for δ in (1 / q^2, 0.5 / q^2, 2 / q^2, 4 / q^2)
            g = ca + dcdρ * BigFloat(δ) * u
            c, ok3 = nucleus(g, p; prec = prec)
            ok3 && exactperiod_ok(c, p) || continue
            abs(c - ca) <= 8 * size_estimate(c, p) && return c
        end
        return nothing
    end
end

#---------------------------------------------------------------------------
# internal coordinates and roots

"""
    locate(A::AngledInternalAddress, ρ; digits=30)

The point with multiplier ρ in the hyperbolic component with address `A` (|ρ| ≤ 1). A `Rational`
ρ = r/q means the boundary point of internal angle r/q, i.e. multiplier e^{2πi r/q}: the root
of the r/q satellite. `locate(A, 1//1)` is a primitive root; use [`root`](@ref) for any root.
"""
function locate(A::AngledInternalAddress, ρ::Number; digits::Int = 30, check::Bool = true)
    C = locate(A; digits, check)
    C.kind == :center || return C
    p = C.period
    prec = max(bitsfor(digits) + 64, precision(real(C.c)))
    ρc = ρ isa Rational ? setprecision(() -> cispi(2 * BigFloat(ρ)), BigFloat, prec) : ρ
    abs(ρc) <= 1 + 1e-12 || throw(ArgumentError("|ρ| must be at most 1"))
    c, z, ok = interior_point(C.c, p, ρc; prec = prec, steps = 32)
    ok || return failed("Newton's method in multiplier coordinates did not converge")
    mc = certify_multiplier_point(z, c, p, ρ; prec = prec)
    kind = (ρ isa Rational || abs(abs(ρc) - 1) < 1e-12) ? :root : :interior
    return Location(kind; c = mc.ok ? mc.c : c, radius = mc.ok ? mc.radius : big(NaN), certified = mc.ok,
                    identity = C.identity, period = p, angles = kind == :root && ρ == 1 ? C.angles : Any[],
                    address = A, multiplier = ρ,
                    notes = ["continued from the center in multiplier coordinates",
                             mc.ok ? "Krawczyk certificate: exactly one (z, c) with f^$p(z) = z, (f^$p)'(z) = ρ in the box" :
                                     "certificate failed: $(mc.reason)"])
end

"""
    root(A::AngledInternalAddress; digits=30)

The root of the hyperbolic component with address `A`: the landing point of its two external
angles. For a satellite component (the last step of `A` is n —r/q→ qn) this is the point of
internal angle r/q of its parent; for a primitive one the point of multiplier 1. The main
cardioid's root is 1/4.
"""
function root(A::AngledInternalAddress; digits::Int = 30, check::Bool = true)
    validate(A)
    n = length(A.addr)
    n == 1 && return Location(:root; c = big(1) / 4, radius = 0, certified = true, identity = :certified, period = 1,
                              angles = [0 // 1], address = A, multiplier = 1, notes = ["c = 1/4 exactly"])
    θs = sort(Rational.(criticalanglesof(A)))
    if issatellitestep(A, n - 1)
        parent = AngledInternalAddress(A.addr[1:(n - 1)], A.angles[1:(n - 2)])
        L = locate(parent, A.angles[n - 1]; digits, check)
        push!(L.notes, "satellite: the point of internal angle $(A.angles[n - 1]) of the parent $(A.addr[n - 1])")
    else
        L = locate(A, 1 // 1; digits, check)
        push!(L.notes, "primitive: the point of multiplier 1")
    end
    L.address = A
    L.period = A.addr[end]
    L.angles = Any[_smallint(Rational{BigInt}(t)) for t in θs]
    return L
end

root(θ::Rational; kwargs...) = root(AngledInternalAddress(θ); kwargs...)

#---------------------------------------------------------------------------
# irrational (or any) angles given by their binary expansion

"""
    locate(θ::LazySequence{Digit{2}}; digits=30, depth=200, maxperiod=2^16, maxtime=120)

The landing point of the parameter ray of an angle given by its (lazy) binary expansion,
typically irrational (use an exact `Rational` for rational angles). The angled internal address
of θ is computed from its digits, and the landing point is found as the limit of the centers of
its truncations, as for an infinite address (`locate(::InfiniteAngledInternalAddress)`): this
is the point of M whose fiber the ray lands in. If that fails, the ray itself is traced inwards
to `depth` and the point reached is returned, with its estimated distance to M. Both results are
`:approximate`.
"""
function locate(θ::LazySequence{Digit{2}}; digits::Int = 30, depth::Int = 200, maxperiod::Int = 2^16,
                maxtime::Real = 120)
    A = AngledInternalAddress(θ)
    L = try
        _locate_limit(A; digits, maxperiod, maxtime)
    catch e
        e isa NotDetermined || rethrow()
        failed("the digits of θ do not determine enough of its address: ", e.msg)
    end
    if L.kind != :failed
        L.angles = Any[θ]
        pushfirst!(L.notes, "the angled internal address of θ, computed from its digits")
        return L
    end
    B = _locate_boundary_landing(A, θ; digits)
    B === nothing || return B
    prec = max(bitsfor(digits), depth + 64)
    R = ParameterRay(θ; prec = prec)
    advance!(R, depth)
    c = R.c
    z = zero(c); dz = zero(c)
    d = setprecision(BigFloat, prec) do
        for _ in 1:R.level
            dz = 2z * dz + 1
            z = z^2 + c
        end
        2 * abs(z) * log(abs(z)) / abs(dz)
    end
    return Location(:approximate; c = c, radius = d, angles = [θ], address = A,
                    notes = [L.notes..., "point on the parameter ray at depth $depth; dist(c, M) ≤ $(Float64(d)) (estimate from the potential); the ray lands at a point of M near it"])
end

# The address of θ stops at a component W (period p): θ lies in no sublimb of W, so its ray
# lands on ∂W (a Siegel or Cremer parameter, or a root). Then θ is the tuning of an angle η of
# the main cardioid: its digits come in blocks of length p, each the period of one of the two
# root angles θ₋ < θ₊ of W (Douady's tuning: 0 ↦ θ₋, 1 ↦ θ₊). The landing point of η has
# internal angle t = the frequency of the digit 1 in η (η's orbit is a rotation set of rotation
# number t), and tuning keeps internal angles, so the parameter is the point of W with
# multiplier e^{2πit}. A balanced sequence has |#1(n) - nt| < 1, so N blocks give t to ±1/N.
function _locate_boundary_landing(A, θ; digits, nblocks::Int = 20_000)
    m = knownlength(A.addr, 64)
    W = truncate(A, m)
    p = W.addr[end]
    w₋, w₊ = if m == 1
        [0], [1]
    else
        θs = sort(Rational.(criticalanglesof(W)))
        [Int(d) for d in BinaryExpansion(θs[1]).items], [Int(d) for d in BinaryExpansion(θs[2]).items]
    end
    (length(w₋) == p && length(w₊) == p) || return nothing
    ones_ = 0
    N = 0
    for b in 1:nblocks
        blk = try
            [Int(θ[(b - 1) * p + i]) for i in 1:p]
        catch e
            e isa NotDetermined || rethrow()
            break
        end
        blk == w₊ ? (ones_ += 1) : (blk == w₋ || return nothing)
        N += 1
    end
    N >= 16 || return nothing
    t = ones_ / N
    C = m == 1 ? Location(:center; c = 0, radius = 0, certified = true, period = 1) : locate(W; digits, check = false)
    C.kind == :center || return nothing
    prec = bitsfor(digits) + 64
    c, z, ok = interior_point(C.c, p, setprecision(() -> cispi(2 * BigFloat(t)), BigFloat, prec); prec = prec, steps = 32)
    ok || return nothing
    J = setprecision(() -> jets(z, c, p), BigFloat, prec)
    dcdρ = abs((J.Fz - 1) / ((J.Fz - 1) * J.Fzc - J.Fc * J.Fzz))
    return Location(:approximate; c = c, radius = 2π * dcdρ / N, period = p, angles = [θ], address = W,
                    multiplier = t,
                    notes = ["the address of θ stops at $(join(W.addr, " → ")): θ lies in no sublimb, so its ray lands on the boundary of that component",
                             "internal angle t ≈ $(Float64(t)) (frequency of the root word in $N blocks of θ, ±1/$N); c is the point of multiplier e^{2πit}; the radius is the resulting estimate"])
end

#---------------------------------------------------------------------------
# identify: parameter -> description

"""
    Identification

The result of [`identify`](@ref). `kind` is

- `:exterior`: c ∉ M (certified escape). `angles[1]` is the external angle of c, a
  `LazyBinaryExpansion` with the digits that the ray traced outwards determines; `address` is the
  (infinite) angled internal address of that angle, of which the computable entries are the
  hyperbolic components whose wakes contain c; `distance` estimates dist(c, M).
- `:interior`: c is in a hyperbolic component (certified attracting cycle); `address` is its
  angled internal address (certified when `certified`), `center` its center, `multiplier` the
  multiplier ρ(c) of the attracting cycle (the internal coordinate of c).
- `:misiurewicz`: c is within `distance` of the certified Misiurewicz parameter `location`.
- `:boundary`: c is within `distance` of the point of the boundary of the hyperbolic component
  `address` with internal angle `multiplier`.
- `:undecided`: none of the above could be shown at this precision; `address` is the common part
  of the addresses of exterior points around c, if any.
"""
mutable struct Identification
    kind::Symbol
    certified::Bool
    c::Complex
    period::Int
    address::Any
    angles::Vector{Any}
    center::Any
    multiplier::Any
    distance::Any
    location::Any
    notes::Vector{String}
end
Identification(kind, c; certified = false, period = 0, address = nothing, angles = Any[], center = nothing,
               multiplier = nothing, distance = nothing, location = nothing, notes = String[]) =
    Identification(kind, certified, c, period, address, Any[angles...], center, multiplier, distance, location, notes)

function Base.show(io::IO, I::Identification)
    print(io, "Identification(:", I.kind, I.certified ? ", certified" : "", ")")
    I.period > 0 && print(io, "\n  period ", I.period)
    if I.address !== nothing
        s = sprint(show, I.address)
        print(io, "\n  address ", split(s, '\n')[end])
    end
    isempty(I.angles) || print(io, "\n  external angle(s) ", join(string.(I.angles), ", "))
    I.center !== nothing && print(io, "\n  center ≈ ", ComplexF64(I.center))
    I.multiplier !== nothing && print(io, "\n  multiplier ", I.multiplier isa Number && !(I.multiplier isa Rational) ? ComplexF64(I.multiplier) : I.multiplier)
    I.distance !== nothing && print(io, "\n  distance ", Float64(I.distance))
    for n in I.notes
        print(io, "\n  · ", n)
    end
end

_prec(c::Complex{BigFloat}) = precision(real(c))
_prec(c::Complex) = 53

"""
    identify(c; pmax=256, maxiter=200_000, maxtype=24, tol=nothing, certify=true)

Say which part of the Mandelbrot set the parameter c is in (see [`Identification`](@ref)):

1. exterior: certified escape; the external angle of c is read off by tracing its parameter ray
   outwards, and the angled internal address of that angle says in which wakes c lies;
2. interior: a certified attracting cycle; the component is identified by
   [`parameter_address`](@ref) (Koebe chain to the center, root angle, spider identity
   certificate);
3. Misiurewicz: Newton's method for f^{q+p}(0) = f^q(0), q + p ≤ `maxtype`, converges to a
   certified Misiurewicz parameter within `tol` of c; its external angles are read off by
   tracing rays outwards from nearby exterior points and confirmed by locating them again;
4. boundary of a hyperbolic component: a cycle of period ≤ `pmax ÷ 10` with |ρ| within `tol`
   of 1; the component is identified from its center;
5. otherwise `:undecided`, with the combinatorial information that exterior points around c give.

`tol` defaults to 10⁻⁸ for Float64 input and to 2^(-precision/2) for BigFloat input.
"""
function identify(c::Complex; pmax::Int = 256, maxtype::Int = 24, tol = nothing, certify::Bool = true,
                  maxiter::Int = 200_000)
    cprec = _prec(c)
    tol = something(tol, c isa Complex{BigFloat} ? BigFloat(2)^(-cprec ÷ 2) : 1e-8)
    # 1. exterior (cheap and certified); very close to M, also name the Misiurewicz point or
    #    component boundary next to it
    n = certify_escape(c; maxiter = min(maxiter, 100_000), prec = max(128, 2cprec))
    if n > 0
        I = _identify_exterior(c, n)
        if I.distance !== nothing && I.distance < tol
            near = _identify_misiurewicz(c, maxtype, tol)
            near === nothing && (near = _identify_boundary(c, min(pmax, 64), tol))
            if near !== nothing
                I.location = near
                push!(I.notes, "c is within $(Float64(near.distance)) of: " * replace(sprint(show, near), "\n" => "\n    "))
            end
        end
        return I
    end
    # 2. interior, quick search (most hyperbolic parameters have a small period)
    I = _identify_interior(c, min(pmax, 64), min(maxiter, 20_000), certify, tol)
    I === nothing || return I
    # 3. Misiurewicz, 4. boundary of a component (neutral cycle)
    I = _identify_misiurewicz(c, maxtype, tol)
    I === nothing || return I
    I = _identify_boundary(c, min(pmax, 100), tol)
    I === nothing || return I
    # 2'. interior, full search
    if pmax > 64 || maxiter > 20_000
        I = _identify_interior(c, pmax, maxiter, certify, tol)
        I === nothing || return I
    end
    # 5. undecided
    return _identify_undecided(c, tol)
end

function _identify_interior(c, pmax, maxiter, certify, tol)
    cyc = find_attracting_cycle(c; pmax = pmax, maxiter = maxiter)
    cyc === nothing && return nothing
    # an attracting cycle that is numerically neutral: c is (within rounding) on the boundary
    abs(cyc[3]) > 1 - max(tol, 1e-10) && return _identify_boundary(c, cyc[1], tol; only = cyc[1])
    r = parameter_address(c; pmax = pmax, maxiter = maxiter, certify = certify)
    r.status == :interior || return nothing
    I = Identification(:interior, c; certified = r.certified, period = r.period, address = r.address,
                       angles = r.angle === nothing ? Any[] : Any[_smallint(r.angle)],
                       center = r.center, multiplier = cyc[3],
                       notes = ["c is in a hyperbolic component (certified attracting cycle of period $(r.period))", r.reason])
    r.center !== nothing && push!(I.notes, "center within $(Float64(r.center_err)) of the center shown (certified)")
    return I
end

identify(x::Real; kwargs...) = identify(complex(x); kwargs...)

function _identify_exterior(c, n)
    cprec = _prec(c)
    # distance estimate first: it sets the working precision of the outward ray
    z = c; dz = one(c)
    for _ in 1:(n + 20)
        abs(z) > 1e100 && break
        dz = 2z * dz + 1
        z = z^2 + c
    end
    d = 2 * abs(z) * log(abs(z)) / abs(dz)
    # The ray from c outwards only has to resolve c relative to its distance from M; the
    # angle x_n is kept to working precision (x/2 and (x+1)/2 drop the low digits), and the
    # digits are read off one level at a time, so no precision proportional to n is needed.
    # (Checked against 2n+64 bits on points with escape time up to 1743: identical digits.)
    need = 48 + ceil(Int, max(0.0, -log2(Float64(d))))
    prec = need <= 53 && cprec == 53 ? 53 : max(cprec, need)
    bits = if prec == 53
        exray_out(ComplexF64(c))
    else
        setprecision(() -> exray_out(Complex{BigFloat}(c)), BigFloat, prec)
    end
    notes = ["c ∉ M: certified escape, |f^$n(0)| > max(2, |c|)"]
    bits === nothing && return Identification(:exterior, c; certified = true, notes = notes)
    θ = LazyBinaryExpansion(bits)
    A = AngledInternalAddress(θ)
    m = knownlength(A.angles, 1000)
    push!(notes, "external angle 0.$(join(bits)) ($(length(bits)) binary digits, from the ray traced outwards)")
    if m >= 1
        W = truncate(A, m + 1)
        push!(notes, "c lies in the wakes of the components of $(join(W.addr, " → ")) (the address of the angle, as far as its digits determine it)")
    end
    push!(notes, "estimated distance to M: $(Float64(d))")
    return Identification(:exterior, c; certified = true, address = m >= 1 ? truncate(A, m + 1) : nothing,
                          angles = [θ], distance = d, notes = notes)
end

function _identify_misiurewicz(c, maxtype, tol)
    prec = max(128, 2 * _prec(c))
    cb = setprecision(() -> Complex{BigFloat}(c), BigFloat, prec)
    best = nothing
    for total in 2:maxtype, q in 1:(total - 1)
        p = total - q
        cm, ok = misiurewicz(cb, q, p; prec = prec, maxit = 60)
        ok || continue
        abs(cm - cb) <= tol || continue
        t = setprecision(() -> criticalorbittype(cm, q, p; tol = BigFloat(2)^(-prec ÷ 3)), BigFloat, prec)
        t === nothing && continue
        best = (cm, t...)
        break
    end
    best === nothing && return nothing
    cm, q, p = best
    mc = certify_misiurewicz(cm, q, p; prec = prec)
    mc.ok || return nothing
    notes = ["within $(Float64(abs(cm - cb))) of a Misiurewicz parameter of critical preperiod $q and cycle period $p (Krawczyk certificate)"]
    θs = _misiurewicz_angles(mc.c, q, p, prec)
    L = nothing
    for θ in θs
        Lθ = locate(θ; digits = 20, check = false)
        if Lθ.kind == :misiurewicz && abs(Lθ.c - mc.c) <= 2 * (Lθ.radius + mc.radius)
            L = L === nothing ? Lθ : L
            L.angles = unique(vcat(L.angles, Any[θ]))
        end
    end
    if L === nothing
        push!(notes, "no external angle confirmed")
        return Identification(:misiurewicz, c; certified = true, period = p, distance = abs(cm - cb),
                              location = Location(:misiurewicz; c = mc.c, radius = mc.radius, certified = true,
                                                  period = p, preperiod = q), notes = notes)
    end
    L.identity = :verified
    push!(notes, "external angle(s) $(join(L.angles, ", ")): rays traced outwards near it, confirmed by locating each angle again")
    return Identification(:misiurewicz, c; certified = true, period = p, address = AngledInternalAddress(L.angles[1]),
                          angles = L.angles, distance = abs(cm - cb), location = L, notes = notes)
end

# preperiodic angles of type (q - 1, k·p) read off rays traced outwards from points around c
function _misiurewicz_angles(cm, q, p, prec)
    l = q - 1
    found = Rational{BigInt}[]
    # The escape time from distance r grows only like log(1/r): for long cycles (1/38 has
    # type (2, 18)) the rays must start very close to c to show l + 3k digits, so the radii go
    # down to 1e-26 (c itself is known to far better than that).
    prec = max(prec, 160)
    for r in (1e-3, 1e-5, 1e-8, 1e-11, 1e-15, 1e-20, 1e-26), j in 0:15
        u = setprecision(BigFloat, prec) do
            cm + BigFloat(r) * (1 + abs(cm)) * cispi(BigFloat(2j) / 16 + BigFloat(1) / 37)
        end
        certify_escape(u; maxiter = 4_000, prec = prec) > 0 || continue
        bits = setprecision(() -> exray_out(u; maxiter = 4_000), BigFloat, prec)
        bits === nothing && continue
        # the ray from a point at distance r follows the rays landing at c for most of its
        # digits and then turns away: require the period k to hold on at least 2k digits and
        # on half of the digits after the preperiod (candidates are checked later)
        for k in p .* (1:8)
            length(bits) >= l + 3k || continue
            matched = 0
            while l + k + matched + 1 <= length(bits) && bits[l + k + matched + 1] == bits[l + matched + 1]
                matched += 1
            end
            (matched >= 2k && matched >= 0.5 * (length(bits) - l - k)) || continue
            pre = foldl((a, b) -> 2a + b, bits[1:l]; init = big(0))
            rep = foldl((a, b) -> 2a + b, bits[(l + 1):(l + k)]; init = big(0))
            θ = (pre * (big(2)^k - 1) + rep) // ((big(2)^k - 1) * big(2)^l)
            θ = mod(θ, 1)
            angletype(θ)[1] == l || continue
            θ in found || push!(found, θ)
            break
        end
    end
    return found
end

function _identify_boundary(c, pmax, tol; only = nothing)
    prec = max(128, 2 * _prec(c))
    cb = setprecision(() -> Complex{BigFloat}(c), BigFloat, prec)
    z = zero(c)
    for _ in 1:10_000
        z = z^2 + c
        abs2(z) > 4 && return nothing
    end
    for p in (only === nothing ? (1:pmax) : (only:only))
        # Newton's method converges only linearly to a (nearly) multiple fixed point of f^p, as
        # at a parabolic parameter: accept a small residual instead of a small step
        w = z
        for _ in 1:200
            J = jets(w, c, p)
            dw = (J.F - w) / (J.Fz - 1)
            isfinite(dw) || break
            w -= dw
            abs(dw) <= 1e3 * eps(real(typeof(c))) * (1 + abs(w)) && break
        end
        abs(iterate_f(w, c, p) - w) <= sqrt(eps(real(typeof(c)))) * (1 + abs(w)) || continue
        any(d -> p % d == 0 && abs(iterate_f(w, c, d) - w) <= sqrt(eps(real(typeof(c)))) * (1 + abs(w)), 1:(p - 1)) && continue
        ρ = jets(w, c, p).Fz
        # at a rounded parabolic parameter |ρ| - 1 is of the order of the square root of the
        # rounding error relative to the component: allow 10⁻³ here and require the boundary
        # point found below to be within tol of c
        abs(abs(ρ) - 1) <= 1e-3 || continue
        # the point of ∂W with this internal angle, and the component from its center
        ρb = ρ / abs(ρ)
        zb, cbb, ok2 = setprecision(BigFloat, prec) do
            interior_newton(Complex{BigFloat}(w), cb, p, Complex{BigFloat}(ρb))
        end
        ok2 || continue
        abs(cbb - cb) <= max(tol, 1e-10) * (1 + abs(cb)) || continue
        mp = certify_multiplier_point(zb, cbb, p, ρb; prec = prec)
        # continue inwards to the center
        cc, zc, ok3 = setprecision(BigFloat, prec) do
            zz, cx = zb, cbb
            for j in 31:-1:0
                zz, cx, okj = interior_newton(zz, cx, p, (BigFloat(j) / 32) * ρb)
                okj || return (cx, zz, false)
            end
            (cx, zz, true)
        end
        ok3 || continue
        cc, _ = nucleus(cc, p; prec = prec)
        r = parameter_address(cc; pmax = p)
        notes = ["c is within $(Float64(abs(cbb - cb))) of the point of internal angle $(Float64(mod(angle(ρb) / (2π), 1))) on the boundary of a component of period $p",
                 mp.ok ? "that boundary point is certified (Krawczyk)" : "boundary point not certified: $(mp.reason)",
                 r.status == :interior ? "component: $(r.reason)" : "component not identified"]
        # a rational internal angle r/q (q small): the root of the r/q satellite of the component
        t = mod(Float64(angle(ρb) / (2π)), 1)
        tq = rationalize(Int, t; tol = 1e-9)
        if r.status == :interior && r.address !== nothing && denominator(tq) <= 1000 && abs(Float64(tq) - t) < 1e-9
            if tq == 0
                push!(notes, "internal angle 0: the root of this component")
            else
                S = AngledInternalAddress(vcat(r.address.addr, denominator(tq) * p),
                                          Rational[r.address.angles..., tq])
                push!(notes, "internal angle $(tq): the root of the $(tq) satellite, address $(join(addressparts(S), " "))" *
                             (try; " (external angles " * join(sort(Rational.(criticalanglesof(S))), ", ") * ")"; catch; ""; end))
            end
        end
        return Identification(:boundary, c; certified = mp.ok, period = p,
                              address = r.status == :interior ? r.address : nothing,
                              angles = r.angle === nothing ? Any[] : Any[_smallint(r.angle)],
                              center = cc, multiplier = ρ, distance = abs(cbb - cb), notes = notes)
    end
    return nothing
end

function _identify_undecided(c, tol)
    prec = max(128, 2 * _prec(c))
    words = Vector{Vector{Int}}()
    radius = big(0.0)
    # rays are traced out only from points that escape within 3000 iterations (the cost of a
    # ray is quadratic in the escape time); farther points first, then closer ones
    for r in (1e-4, 1e-6, max(tol, 1e-12))
        for j in 0:15
            u = setprecision(BigFloat, prec) do
                Complex{BigFloat}(c) + BigFloat(r) * cispi(BigFloat(2j) / 16 + BigFloat(1) / 37)
            end
            certify_escape(u; maxiter = 3_000, prec = prec) > 0 || continue
            bits = setprecision(() -> exray_out(u; maxiter = 3_000), BigFloat, prec)
            bits === nothing || push!(words, bits)
        end
        radius = BigFloat(r)
    end
    notes = ["no escape, no attracting cycle, no Misiurewicz point or neutral cycle found near c"]
    isempty(words) && return Identification(:undecided, c; notes = notes)
    # c lies in the wakes that contain the angles of all these exterior points
    θs = [LazyBinaryExpansion(w) for w in words]
    As = [AngledInternalAddress(θ) for θ in θs]
    m = 0
    while all(A -> isdetermined(A.angles, m + 1), As) && all(A -> A[m + 1] == As[1][m + 1], As)
        m += 1
        m > 1000 && break
    end
    push!(notes, "$(length(words)) exterior points at distance $(Float64(radius)) around c; the address shown is what their external angles have in common, so c lies in (or within $(Float64(radius)) of) the wakes of those components")
    return Identification(:undecided, c; address = m >= 1 ? truncate(As[1], m + 1) : nothing, notes = notes)
end
