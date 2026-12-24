#=
Infinite (angled) internal addresses.

A finite internal address 1 → s_1 → ... → s_n describes a periodic kneading sequence, i.e. a
hyperbolic component (the existing `InternalAddress` / `AngledInternalAddress`). Every other
parameter of the Mandelbrot set has an infinite address: Misiurewicz parameters (preperiodic
kneading sequence), parameters with irrational external angles, infinitely renormalizable
parameters, ... Truncating an infinite angled internal address after n entries gives the angled
internal address of a hyperbolic component W_n (the lowest-period component between W_{n-1} and
the parameter), so `truncate` maps the new types to the old ones and every existing algorithm
(Hubbard trees, embeddings, the spider) applies to the truncations.

Terms are computed lazily (`LazySequence`) and exactly: entry s_{k+1} = ρ(s_k) from the
kneading sequence ν, the denominator of the k-th angle from ν (TreesBook Lemma 11.? via
`denominator_at`), and its numerator from an external angle θ of the parameter
(TreesBook Lemma 11.14, as in `AngledInternalAddress(θ)`).
=#

const MAXLOOK = Ref(100_000)

const _A2 = KneadingSymbol{2}(1)
const _B2 = KneadingSymbol{2}(2)
flip(s::KneadingSymbol{2}) = s == _A2 ? _B2 : _A2

# Kneading symbols of different alphabets compare by their letter; `*` differs from A and B.
symbolkey(s::KneadingSymbol{N}) where {N} = s.value <= 2 ? s.value : 3

"""
    rhoof(K, n; maxlook)

ρ_ν(n) = min{ q > n : ν_q ≠ ν_{q-n} } for a kneading sequence ν = `K` (TreesBook,
Definition 2.2). Returns `nothing` for ρ(n) = ∞, which happens exactly when ν is periodic and
n is a multiple of its period. For a `LazySequence` that agrees with its n-shift on more than
`maxlook` symbols, throws `NotDetermined`.
"""
function rhoof(K::AbstractSequence, n::Int; maxlook::Int = MAXLOOK[])
    if K isa Sequence && K.preperiod == 0 && mod(n, K.period) == 0
        return nothing
    end
    q = n + 1
    while symbolkey(K[q]) == symbolkey(K[q - n])
        q += 1
        if q - n > maxlook
            K isa Sequence && error("ρ($n) is not finite but the sequence is not periodic?")
            throw(NotDetermined("ρ($n): the kneading sequence agrees with its $n-shift on $maxlook symbols"))
        end
    end
    return q
end

"""
    denominator_at(K, s, snext)

The denominator q of the angle between the entries `s` → `snext` of an angled internal
address with kneading sequence `K` (TreesBook p. 145): with r ∈ {1, …, s},
r ≡ snext (mod s), q = (snext - r)/s + 1 if s is in the ρ-orbit of r, and + 2 otherwise.
"""
function denominator_at(K::AbstractSequence, s::Int, snext::Int)
    r = mod1(snext, s)
    x = r
    while x < s
        y = rhoof(K, x)
        y === nothing && break
        x = y
    end
    return x == s ? (snext - r) ÷ s + 1 : (snext - r) ÷ s + 2
end

#---------------------------------------------------------------------------
# angles: exact rationals and (lazy) binary expansions

"""
    doublings(θ, m)

2^m θ mod 1, exactly (`Rational`), or as the shifted digit sequence (binary expansion).
"""
function doublings(θ::Rational, m::Integer)
    a, b = numerator(θ), denominator(θ)
    T = typeof(b)
    return T(mod(widen(a) * powermod(widen(T(2)), m, widen(b)), widen(b))) // b
end
doublings(θ::AbstractSequence{Digit{2}}, m::Integer) = m == 0 ? θ : shiftby(θ, Int(m))

# compare the digit sequences x_{i}, x_{i+1}, ... and y_{j}, y_{j+1}, ... lexicographically
function _cmpdigits(x, i::Int, y, j::Int, maxlook::Int)
    for k in 0:(maxlook - 1)
        a = Int(x[i + k]); b = Int(y[j + k])
        a == b || return a < b ? -1 : 1
    end
    throw(NotDetermined("two angles agree on $maxlook binary digits"))
end

"""
    angle_leq_doubled(θ, m)

Whether 2^m θ ≤ θ (mod 1), exactly for `Rational` θ and by comparing digits for a binary
expansion.
"""
angle_leq_doubled(θ::Rational, m::Integer) = doublings(θ, m) <= θ
function angle_leq_doubled(θ::AbstractSequence{Digit{2}}, m::Integer; maxlook::Int = MAXLOOK[])
    m == 0 && return true
    θ isa Sequence && return Rational(doublings(θ, m)) <= Rational(θ)
    return _cmpdigits(θ, Int(m) + 1, θ, 1, maxlook) <= 0
end

"""
    numerator_at(θ, s, q)

The numerator of the angle with denominator q at the entry s of the angled internal address
of an external angle θ (TreesBook Lemma 11.14): #{ 0 ≤ j ≤ q-2 : 2^{js} θ ≤ θ }.
"""
numerator_at(θ, s::Int, q::Int) = count(j -> angle_leq_doubled(θ, j * s), 0:(q - 2))

"""
    LazyBinaryExpansion(f::Function)
    LazyBinaryExpansion(bits::AbstractVector{<:Integer})
    LazyBinaryExpansion(x::Real)

The binary expansion 0.b₁b₂b₃… of an angle as a `LazySequence{Digit{2}}`, for angles that need
not be rational: `f(n)` returns the digit b_n. From a vector, only the given digits are known
and later ones throw `NotDetermined` (an angle known to finite precision). From a real number
x ∈ [0, 1), the digits that its precision determines are known.
"""
LazyBinaryExpansion(f::Function) = LazySequence{Digit{2}}(n -> Digit{2}(Int(f(n))), Val(:index))
function LazyBinaryExpansion(bits::AbstractVector{<:Integer})
    v = Digit{2}.(Int.(bits))
    return LazySequence{Digit{2}}(n -> n <= length(v) ? v[n] :
                                  throw(NotDetermined("only $(length(v)) binary digits of the angle are known")),
                                  Val(:index))
end
function LazyBinaryExpansion(x::Real)
    0 <= x < 1 || throw(ArgumentError("an angle must be in [0, 1)"))
    x isa Rational && return LazySequence(BinaryExpansion(x))
    N = x isa BigFloat ? precision(x) - 2 : 51
    xb = big(x)
    bits = Int[]
    for _ in 1:N
        xb *= 2
        b = xb >= 1 ? 1 : 0
        push!(bits, b)
        xb -= b
    end
    return LazyBinaryExpansion(bits)
end
const LazyBinaryExpansion_T = LazySequence{Digit{2}}

"""
    KneadingSequence(θ::LazySequence{Digit{2}})

The kneading sequence of an angle given by its (lazy) binary expansion: ν_n = A if
2^{n-1}θ ∈ (θ/2, (θ+1)/2) and B if it is in the complement; this is decided by comparing
digit sequences (θ/2 = 0θ, (θ+1)/2 = 1θ). For a periodic θ some 2^{n-1}θ equals θ/2 or
(θ+1)/2, the comparison never ends and `NotDetermined` is thrown: use exact `Rational` angles
for those.
"""
function KneadingSequence(θ::LazySequence{Digit{2}}; maxlook::Int = MAXLOOK[])
    zeroθ = prepend(θ, Digit{2}(0))
    oneθ = prepend(θ, Digit{2}(1))
    return LazySequence{KneadingSymbol{2}}(n -> begin
        above = _cmpdigits(θ, n, zeroθ, 1, maxlook) > 0
        below = _cmpdigits(θ, n, oneθ, 1, maxlook) < 0
        above && below ? _A2 : _B2
    end, Val(:index))
end

#---------------------------------------------------------------------------
# infinite internal addresses

"""
    InfiniteInternalAddress

An infinite internal address 1 = s₀ < s₁ < s₂ < …, with its kneading sequence. Construct it
from a kneading sequence that is not periodic (`InternalAddress(K)` does this for a preperiodic
`K`), or from a rule `k -> s_k` with [`InfiniteInternalAddress(f)`](@ref).
`truncate(A, n)` is the finite `InternalAddress` of the first n entries.
"""
struct InfiniteInternalAddress
    entries::LazySequence{Int}
    kneading::AbstractSequence
end

function _entries_from_kneading(K::AbstractSequence)
    return LazySequence{Int}(terms -> begin
        isempty(terms) && return 1
        s = rhoof(K, terms[end])
        s === nothing && throw(NotDetermined("the internal address is finite"))
        s
    end)
end

InfiniteInternalAddress(K::AbstractSequence) = InfiniteInternalAddress(_entries_from_kneading(K), K)

"""
    kneading_from_entries(entries)

The kneading sequence (A/B) of an internal address, lazily: ν₁ = A; for s_k < j < s_{k+1},
ν_j = ν_{j-s_k}; and ν_{s_{k+1}} ≠ ν_{s_{k+1}-s_k} (TreesBook Lemma 2.? / the recursion in
`KneadingSequence(::InternalAddress)`).
"""
function kneading_from_entries(entries::AbstractVector{Int})
    nu = KneadingSymbol{2}[_A2]
    for k in 1:(length(entries) - 1)
        s, t = entries[k], entries[k + 1]
        for j in (length(nu) + 1):(t - 1)
            push!(nu, nu[j - s])
        end
        push!(nu, flip(nu[t - s]))
    end
    return nu
end

function _kneading_from_lazy_entries(entries::LazySequence{Int})
    nu = KneadingSymbol{2}[_A2]
    k = Ref(1)   # nu is complete up to entries[k]
    return LazySequence{KneadingSymbol{2}}(n -> begin
        while length(nu) < n
            s, t = entries[k[]], entries[k[] + 1]
            for j in (length(nu) + 1):(t - 1)
                push!(nu, nu[j - s])
            end
            push!(nu, flip(nu[t - s]))
            k[] += 1
        end
        nu[n]
    end, Val(:index))
end

function InfiniteInternalAddress(f::Function)
    entries = LazySequence{Int}(terms -> begin
        k = length(terms) + 1
        s = Int(f(k))
        k == 1 && s != 1 && throw(ArgumentError("an internal address starts with 1"))
        k > 1 && s <= terms[end] && throw(ArgumentError("internal address entries must increase"))
        s
    end)
    return InfiniteInternalAddress(entries, _kneading_from_lazy_entries(entries))
end

Base.getindex(A::InfiniteInternalAddress, k::Int) = A.entries[k]
Base.truncate(A::InfiniteInternalAddress, n::Integer) = InternalAddress(A.entries[1:n])

function Base.show(io::IO, A::InfiniteInternalAddress)
    n = knownlength(A.entries, LAZY_SHOW_TERMS[])
    print(io, "Infinite Internal Address\n", join(A.entries.terms[1:n], "——>"), "——>…")
end

"""
    InfiniteAngledInternalAddress

An infinite angled internal address 1 —a₀→ s₁ —a₁→ s₂ —a₂→ …: `addr[k]` is s_{k-1} and
`angles[k]` the angle between `addr[k]` and `addr[k+1]`. `kneading` is the kneading sequence
and `angle`, if known, an external angle of the parameter it describes. `truncate(A, n)` is the
finite `AngledInternalAddress` of the hyperbolic component W_{n-1} given by the first n entries.

Constructors: `AngledInternalAddress(θ)` for a preperiodic `Rational` θ or a
`LazyBinaryExpansion`, and `InfiniteAngledInternalAddress(f)` with `f(k) = (s_{k-1}, a_{k-1})`.
"""
struct InfiniteAngledInternalAddress
    addr::LazySequence{Int}
    angles::LazySequence{Rational{Int}}
    kneading::AbstractSequence
    angle::Any
end

function InfiniteAngledInternalAddress(θ::Union{Rational,LazySequence{Digit{2}}}, K::AbstractSequence)
    entries = _entries_from_kneading(K)
    angles = LazySequence{Rational{Int}}(terms -> begin
        k = length(terms) + 1
        s, t = entries[k], entries[k + 1]
        q = denominator_at(K, s, t)
        numerator_at(θ, s, q) // q
    end)
    return InfiniteAngledInternalAddress(entries, angles, K, θ)
end

function InfiniteAngledInternalAddress(f::Function)
    cache = Dict{Int,Tuple{Int,Rational{Int}}}()
    entry(k) = get!(() -> (t = f(k); (Int(t[1]), Rational{Int}(t[2]))), cache, k)
    IA = InfiniteInternalAddress(k -> entry(k)[1])
    angles = LazySequence{Rational{Int}}(k -> entry(k)[2], Val(:index))
    return InfiniteAngledInternalAddress(IA.entries, angles, IA.kneading, nothing)
end

"""
    AngledInternalAddress(θ::Rational)
    AngledInternalAddress(θ::LazySequence{Digit{2}})

For periodic θ the (finite) angled internal address of the hyperbolic component whose root
the parameter ray θ lands at. For preperiodic θ, and for an angle given by a lazy binary
expansion, the infinite angled internal address of the landing point of the ray (an
[`InfiniteAngledInternalAddress`](@ref)).
"""
AngledInternalAddress(θ::LazySequence{Digit{2}}) = InfiniteAngledInternalAddress(θ, KneadingSequence(θ))

InternalAddress(A::InfiniteAngledInternalAddress) = InfiniteInternalAddress(A.addr, A.kneading)

Base.getindex(A::InfiniteAngledInternalAddress, k::Int) = (A.addr[k], A.angles[k])

function Base.truncate(A::InfiniteAngledInternalAddress, n::Integer)
    n >= 1 || throw(ArgumentError("keep at least one entry"))
    return AngledInternalAddress(A.addr[1:n], Rational[A.angles[k] for k in 1:(n - 1)])
end

function Base.show(io::IO, A::InfiniteAngledInternalAddress)
    n = knownlength(A.angles, LAZY_SHOW_TERMS[] ÷ 2)
    parts = String[]
    for k in 1:n
        push!(parts, string(A.addr[k], "———", A.angles[k], "——>"))
    end
    print(io, "Infinite Angled Internal Address\n", join(parts), n == LAZY_SHOW_TERMS[] ÷ 2 ? "…" : "?")
end

"""
    isconsistent(A::InfiniteAngledInternalAddress, n)

Check the first `n` angles of `A` against the denominators that its internal address requires
(TreesBook p. 145) and that each numerator is coprime to its denominator. A user-supplied
infinite address that fails this describes no parameter.
"""
function isconsistent(A::InfiniteAngledInternalAddress, n::Integer)
    for k in 1:n
        s, t = A.addr[k], A.addr[k + 1]
        q = denominator_at(A.kneading, s, t)
        a = A.angles[k]
        denominator(a) == q || return false
        0 < a < 1 || return false
    end
    return true
end
