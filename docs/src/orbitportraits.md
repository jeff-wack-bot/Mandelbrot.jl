# Orbit Portraits

Let ``f_c(z) = z^2 + c`` have a periodic orbit ``z_1 \mapsto z_2 \mapsto \cdots \mapsto z_p \mapsto z_1``
on which at least one rational dynamic ray lands. Let ``A_j`` be the set of angles of the
dynamic rays landing at ``z_j``. The collection ``P = \{A_1, \dots, A_p\}`` is the
*orbit portrait* of the orbit [Milnor_2000](@cite) (for fixed points see
[Goldberg_Milnor_1993](@cite)).

Doubling maps each ``A_j`` onto ``A_{j+1}``, preserving cyclic order, and the sets are
pairwise unlinked ([Milnor_2000](@cite), Lemma 2.3). So a portrait is the orbit of the set
``A_1`` under doubling, and it is stored as a periodic `Sequence` of sorted sets.

The shortest complementary arc of all the ``A_j`` is the *characteristic arc*
``(θ_-, θ_+)``. The parameter rays at angles ``θ_-`` and ``θ_+`` land at a common root.
At that root the portrait belongs to a parabolic orbit, and for every parameter in the wake
it belongs to a repelling orbit ([Milnor_2000](@cite), Theorem 1.2). So each periodic
parameter angle ``θ`` determines a portrait. It is the unique portrait whose
characteristic arc has ``θ`` as an endpoint:

```@example portrait
using Mandelbrot
P = OrbitPortrait(3//7)
```

```@example portrait
characteristicarc(P)
```

These are the rays of the airplane's period 3 orbit: two rays land at each point, and each
ray is fixed by the first return map (a *primitive* portrait).

```@example portrait
P.period, P.valence, P.rayperiod, isprimitive(P)
```

In a *satellite* portrait the rays at each point form one cycle of the first return map.
Here are the rabbit's ``α`` fixed point and a period 3 orbit with ray period 6:

```@example portrait
OrbitPortrait(1//7), OrbitPortrait(4//9)
```

The sets can also be given directly. They are checked against Milnor's conditions:

```@example portrait
OrbitPortrait([[11//31, 12//31], [22//31, 24//31], [13//31, 17//31], [3//31, 26//31], [6//31, 21//31]])
```

## How the portrait of an angle is computed

The other endpoint ``θ'`` of the characteristic arc is found from the kneading sequence. In
the primitive case the rays ``θ`` and ``θ'`` land together, so ``θ'`` has the same
itinerary as ``θ`` with respect to the partition of the circle by ``θ/2`` and
``(θ+1)/2``, except for the last symbol. Such an angle is a fixed point of a composition of
inverse branches of doubling, which is computed exactly. In the satellite case
``A_1 = \{2^{kd}θ\}`` for a proper divisor ``d`` of the period of ``θ``. Each candidate
is checked against Milnor's conditions, and the one whose characteristic arc ends at ``θ``
is returned.
