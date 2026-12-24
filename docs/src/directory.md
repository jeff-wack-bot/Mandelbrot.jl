# The directory: descriptions and parameters

Mandelbrot.jl can be used as a directory of the Mandelbrot set ``M``:

- [`locate`](@ref) finds the part of ``M`` that a combinatorial description names;
- [`identify`](@ref) says which part of ``M`` a parameter ``c`` is in, and gives its description.

## Descriptions

| description | type | what `locate` returns |
|---|---|---|
| periodic external angle | `Rational` (odd denominator) | the center of the hyperbolic component whose root the ray lands at |
| preperiodic external angle | `Rational` (even denominator) | the Misiurewicz parameter where the ray lands |
| any angle, by its digits | [`LazyBinaryExpansion`](@ref) | the landing point: limit of the centers of its address truncations, or a point of a component boundary (Siegel/Cremer) |
| finite angled internal address | `AngledInternalAddress` | the center of that hyperbolic component |
| infinite angled internal address | [`InfiniteAngledInternalAddress`](@ref) | a Misiurewicz parameter (preperiodic kneading) or the limit of the centers of its truncations (e.g. infinitely renormalizable parameters) |
| address and multiplier | `locate(A, ρ)` | the point of multiplier ρ in the component; `root(A)` its root |

```julia
julia> locate(1//7)            # the rabbit: certified center, identity certified by the spider
julia> locate(9//56)           # a Misiurewicz point where three rays land
julia> locate(AngledInternalAddress([1, 2, 4, 5], Rational[1//2, 1//2, 1//2]))
julia> root(AngledInternalAddress(1//7))
julia> F = InfiniteAngledInternalAddress(k -> (2^(k-1), 1//2))   # 1 → 2 → 4 → 8 → …
julia> locate(F; digits = 20)  # the Feigenbaum point
julia> locate(LazyBinaryExpansion(n -> count_ones(n - 1) % 2))   # Thue–Morse angle: the same point
```

## What is proved

Each [`Location`](@ref) and [`Identification`](@ref) says how much is proved.

- `certified`: existence and type are proved in ball arithmetic (Arb):
  - for centers, the Koebe certificate: an attracting cycle of exact period ``p``, with the center within the radius;
  - for Misiurewicz points, Krawczyk's method: exactly one root of ``f^{q+p}(0) = f^q(0)`` in the disk, with exact preperiod and period;
  - for roots and points with a given multiplier, Krawczyk's method in ``\mathbb{C}^2``;
  - for exterior points, certified escape.
- `identity`: is it the object described, rather than another of the same type?
  - `:certified` comes from the spider identity certificate;
  - `:verified` comes from an independent numerical check: rays traced outwards give back the angle, or the dynamic ray lands at the critical value;
  - `:unchecked` means neither.
- `:approximate` results (limits of nests, irrational angles) have an error *estimate*, not a bound.

## Infinite sequences

Infinite combinatorial objects are [`LazySequence`](@ref)s: their terms are computed on demand
and cached. A term that would need more data than is known (an angle known to finitely many
digits, two angles that agree on too many digits) throws [`NotDetermined`](@ref). The
eventually periodic [`Sequence`](@ref) is still used for rational angles and kneading sequences;
it is exact and can be used as a dictionary key.

Truncating an infinite angled internal address after ``n`` entries gives the address of a
hyperbolic component, so every finite algorithm (Hubbard trees, spiders) applies to the
truncations.

```@docs
locate
root
identify
Location
Identification
validate
LazySequence
NotDetermined
LazyBinaryExpansion
InfiniteInternalAddress
InfiniteAngledInternalAddress
isconsistent
prefix
isdetermined
knownlength
```

## Numerics and certificates

```@docs
ParameterRay
nucleus
misiurewicz
interior_point
exray_out
dynamic_ray
koebe_certify
certify_identity
certify_escape
certify_misiurewicz
certify_multiplier_point
parameter_address
```
