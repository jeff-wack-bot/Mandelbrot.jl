#=
This file defines 'sequences' which represent infinite, eventually periodic indexed collections of items.
=#


"""
    AbstractSequence{T}

One-sided infinite sequences indexed from 1. Two kinds:

- [`Sequence`](@ref): eventually periodic, stored exactly by finitely many items. Equality and
  hashing are exact, so these can be dictionary keys (the Hubbard tree code relies on this).
- [`LazySequence`](@ref): any sequence, given by a rule that computes the next term. Terms are
  computed on demand and cached. Equality is not decidable, so a `LazySequence` is never used as
  a key; it can be compared only on finite prefixes.
"""
abstract type AbstractSequence{T} end

"""
    Sequence{T}(items::Vector{T}, preperiod::Int)

An eventually periodic, one-sided sequence of elements indexed from 1 to infinity. 

`items[1:preperiod]` appears once at the beginning of the sequence, then `items[preperiod+1:end]` repeats forever.
"""
struct Sequence{T} <: AbstractSequence{T}
    items::Vector{T}
    preperiod::Int

    #this inner constructor ensures that all sequences are in reduced form
    function Sequence{T}(items::Vector{T}, preperiod::Int) where {T}
        #first check that the periodic part is prime
        repetend = items[(preperiod + 1):end]
        k = length(repetend)

        if length(repetend) > 1
            for d in divisors(k) #divisors() is defined in Primes.jl
                chunks = collect.(partition(repetend, d))
                if allequal(chunks)
                    repetend = chunks[1]
                    k = length(repetend)
                    break
                end
            end
        end

        if preperiod != 0
            preperiod = copy(items[1:preperiod])
            while !isempty(preperiod) && repetend[end] == preperiod[end]
                pop!(preperiod)
                circshift!(repetend, 1)
            end
            return new{T}(append!(copy(preperiod), repetend), length(preperiod))
        else
            return new{T}(repetend, 0)
        end

    end
end

function Base.getproperty(S::Sequence, sym::Symbol)
    if sym === :period
        return length(S.items) - S.preperiod
    else
        return getfield(S, sym)
    end
end

function Sequence(str::String, preperiod::Int)
    return Sequence{Char}(Vector{Char}(str), preperiod)
end

import Base.==
function ==(x::Sequence, y::Sequence)
    return x.items == y.items && x.preperiod == y.preperiod
end

#allows for accessing elements of a sequence with array syntax.
#Should negative indexing be allowed for strictly periodic sequences?
function Base.getindex(S::Sequence, ii::Int)
    p = S.preperiod
    if ii <= p
        return S.items[ii]
    else
        k = length(S.items) - p
        return S.items[mod1(ii - p, k) + p]
    end
end

function Base.getindex(S::Sequence, I::UnitRange)
    return [S[ii] for ii in I]
end

#Hashing is required to use sequences as dictionary keys
function Base.hash(S::Sequence, h::UInt)
    k = hash(S.preperiod, foldr(hash, S.items; init = UInt(0)))
    return hash(h, hash(:Sequence, k))
end

separator(::Type) = " "

#The vertical bars play the role of the overbar indicating the periodic part of a decimal expansion
#Printing an overbar is possible but looked ugly, so I opted for these vertical bars instead.
#They are intended to evoke musical repeat symbols.
function Base.show(io::IO, S::Sequence{T}) where {T}
    l = S.preperiod
    sep = separator(T)
    join(io, S.items[1:l], sep)
    print(io, "|")
    join(io, S.items[(l + 1):end], sep)
    return print(io, "|")
end

"""
    shift(s::Sequence)

Create a new sequence by discarding the first element of `s`.
"""
function shift(seq::Sequence{T}) where {T}
    if seq.preperiod == 0
        #then seq is periodic
        return Sequence{T}(circshift(copy(seq.items), -1), 0)
    else
        #then the sequence is preperiodic
        return Sequence{T}(collect(Iterators.drop(seq.items, 1)), seq.preperiod - 1)
    end
end

function shiftby(seq::Sequence, n::Int)
    if n < 0
        error("cannot shift a sequence a negative number of times")
    elseif n == 0
        return seq
    elseif n == 1
        return shift(seq)
    else
        return shift(shiftby(seq, n - 1))
    end
end

"""
    prepend(s::Sequence, x)

Create a new sequence with `x` as the first element, followed by `s`.
"""
function prepend(K::Sequence{T}, thing) where {T}
    item = thing isa T ? thing : T(thing)
    return Sequence{T}(pushfirst!(copy(K.items), item), K.preperiod + 1)
end


"""
    prefix(S::AbstractSequence, n)

The first `n` terms of `S` as a `Vector`.
"""
prefix(S::AbstractSequence, n::Integer) = [S[ii] for ii in 1:n]

# Sequences are deliberately not iterable: they are infinite, so `collect`, `in` etc. would
# not terminate. Use `prefix` or ranges.
Base.eltype(::Type{<:AbstractSequence{T}}) where {T} = T

isperiodic(S::Sequence) = S.preperiod == 0
ispreperiodic(S::Sequence) = S.preperiod > 0

#=
Lazy sequences
=#

"""
    NotDetermined(msg)

Thrown when a term of a [`LazySequence`](@ref) cannot be computed from the data that is
known: for example a kneading symbol of an angle of which only finitely many binary digits are
known, or a comparison of two angles that agree on every digit examined.
"""
struct NotDetermined <: Exception
    msg::String
end
Base.showerror(io::IO, e::NotDetermined) = print(io, "NotDetermined: ", e.msg)

"""
    LazySequence{T}(next; label="")

An infinite sequence whose terms are computed on demand: `next(terms)` receives the vector of
the terms computed so far and returns the next one (so a term may depend on all earlier ones,
as for an internal address, where s_{k+1} = ρ(s_k)). Computed terms are cached. `next` may
throw [`NotDetermined`](@ref) when the term depends on data that is not available; the
sequence then simply has no more known terms.

    LazySequence{T}(f::Function, :index)

is the special case `next(terms) = f(length(terms) + 1)`.
"""
mutable struct LazySequence{T} <: AbstractSequence{T}
    next::Any
    terms::Vector{T}
    label::String
end
LazySequence{T}(next; label::AbstractString = "") where {T} = LazySequence{T}(next, T[], String(label))
LazySequence{T}(f, ::Val{:index}; label::AbstractString = "") where {T} =
    LazySequence{T}(terms -> f(length(terms) + 1); label = label)

function Base.getindex(S::LazySequence{T}, n::Int) where {T}
    n >= 1 || throw(BoundsError(S, n))
    while length(S.terms) < n
        push!(S.terms, convert(T, S.next(S.terms)))
    end
    return S.terms[n]
end
Base.getindex(S::LazySequence, I::UnitRange) = [S[ii] for ii in I]

"""
    isdetermined(S, n)

Whether the first `n` terms of `S` can be computed (always true for a `Sequence`).
"""
isdetermined(S::Sequence, n::Integer) = true
function isdetermined(S::LazySequence, n::Integer)
    try
        S[n]
        return true
    catch e
        e isa NotDetermined || rethrow()
        return false
    end
end

"""
    knownlength(S, nmax)

The number of leading terms of `S` (at most `nmax`) that can be computed.
"""
function knownlength(S::LazySequence, nmax::Integer)
    n = 0
    while n < nmax && isdetermined(S, n + 1)
        n += 1
    end
    return n
end
knownlength(S::Sequence, nmax::Integer) = nmax

"""
    LazySequence(S::Sequence)

The same sequence as a `LazySequence` (to mix exact and lazy data in one computation).
"""
LazySequence(S::Sequence{T}) where {T} = LazySequence{T}(n -> S[n], Val(:index))

shift(S::LazySequence{T}) where {T} = LazySequence{T}(n -> S[n + 1], Val(:index))
shiftby(S::LazySequence{T}, k::Int) where {T} = LazySequence{T}(n -> S[n + k], Val(:index))
prepend(S::LazySequence{T}, x) where {T} = LazySequence{T}(n -> n == 1 ? convert(T, x) : S[n - 1], Val(:index))

const LAZY_SHOW_TERMS = Ref(16)

function Base.show(io::IO, S::LazySequence{T}) where {T}
    n = knownlength(S, LAZY_SHOW_TERMS[])
    sep = separator(T)
    isempty(S.label) || print(io, S.label, ": ")
    join(io, S.terms[1:n], sep)
    print(io, n == LAZY_SHOW_TERMS[] ? sep * "…" : (n == 0 ? "?" : sep * "?"))
end

"""
    guessperiodic(v::Vector; minrepeats=2)

Heuristic: the eventually periodic `Sequence` (items, preperiod) with the shortest
preperiod + period that agrees with the finite vector `v` and whose repetend is repeated at
least `minrepeats` times inside `v` after its preperiod. Returns `nothing` if there is none.
The result is a guess about how `v` continues; callers must verify it.
"""
function guessperiodic(v::Vector{T}; minrepeats::Int = 2) where {T}
    N = length(v)
    for total in 1:N, k in 1:total
        l = total - k
        N - l >= minrepeats * k || continue
        all(v[i] == v[i - k] for i in (l + k + 1):N) || continue
        return Sequence{T}(v[1:(l + k)], l)
    end
    return nothing
end
