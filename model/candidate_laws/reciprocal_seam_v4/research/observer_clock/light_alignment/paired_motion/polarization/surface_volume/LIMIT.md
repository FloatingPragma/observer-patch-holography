# Can the two surfaces carry a stable free charge?

**Yes in a specified homogeneous continuation with a changed
electric price per count.** The price in the original finite fork
would diverge under the same refinement. A reflecting wall gives
another, spatially distinct line at the limiting rest frequency.

[Scope](README.md) · [Ruler](RULER.md) · [Free calculation](continuum.py) ·
[Reflecting boundaries](WALL.md) · [Scalar identities](SurfaceVolume.lean)

## What do the clocks compare?

Use [the BC contact](../../../../../../openwave/row_23/blind_gap.py)
at B = 1597177784 and C = 1597177736. Start with a lower single
at B and a neutral upper at C. Read the one-write hop and odd
exchange rates for initial flux 0 and −1. These are ideal local
calculations on the registered v4 contact. Each pair fixes a
detuning to exchange ratio and a list of possible half gaps.
Under a common exchange g and a half gap below 32π per local
material write, the best common exchange agrees within 3 × 10⁻¹⁶.
The next misses by .00392.

    g = π/4,    χ = (d₀−d₋₁)/3 = 1/108.

Here d is half the signed detuning between the two seats. The
predicted (hop, odd) at −3 is (.4996980763, .5265098063).
The hop at zero is identical while its odd rate is .4734901937.
The independent [signed field comparison](../../../../../../openwave/row_26/paired_work.md)
likewise distinguishes opposite work despite agreeing hops. Work
±1/36 in that preparation and the present rest price have different
operational definitions.

For this comparison identify one BC write at the coarsest setting
with one matched count of the [fork](../fixed_fork/README.md).
The fork, choice of rotations, subtraction of the independent
source arms and filled reference are supplied. Partition a field
of −3 as (−2,−1). Adding three units to the first terminal changes
the squared field by −3, to the second by +3. Thus
M = 3χ in coarse angular units. The trunk pays 9χ per link when
empty or doubly occupied relative to single occupation. Fifteen
links cover the transfer norm W = 3π/8. Their price 1.25 equals
the holding strength, which cancels the imbalance. The code
rebuilds the trivalent tree and evolves the occupied sector.

## A uniform array from joint shifts

Extend the complete list of attempted displacements to every
integer triple. This comparison permits all ordered pairs,
including either order of the marks. Use one copy with no
reflection. Each attempted (b,l,r) updates the two planar
addresses by (b,l) and (b,r). In Fourier variables θ dual to
the integer addresses, the phase is the product

    exp(i (b θ₁/2 + l θ₂)) exp(i (b θ₁/2 + r θ₃)).

Only the joint shift is used. Physical displacements d are the
integer displacements times the [recovered basis](RULER.md).
The four single moves have weight 3g/16 each and twelve doubles
have g/16 each. Write c = 3g/16. Then |d| ≤ 1 and
Σ w d dᵀ = 2c I. On the regular array, with length unit a per
step and wavevector k, θ = a F k. The two tag effects give

    Q = Σ w (I + σ·d)(1 − exp(i a d·k))/2 = r I − i σ·v,
    r = Σ w sin²(a d·k/2),      v = Σ w sin(a d·k) d/2.

Here σ are the three Pauli matrices of the specified transport.
Q Q† = (r²+|v|²) I. Both singular values are s = √(r²+|v|²).
Since r ≥ 0, a zero requires unit phase on every move. The list
contains the three primitive integer steps, so this occurs only
at the reciprocal origin modulo 2π in each primitive coordinate.
There is no second low cone in this one-copy rule. Indeed bounded
s/a requires the phases to approach that origin by compactness,
and the linearization of v there is invertible. Hence |k| stays
bounded after choosing the representative near the origin.
The replay also applies the two planar shifts directly on a
5 × 5 × 5 periodic array and checks all 125 modes.

## Two refinements that agree at one resolution

For a = 1/n use n local matched counts per comparison interval.
This keeps the neutral slope finite and nonzero. The two-rail
operator per count and the positive frequency per interval are

    h = [ −mₐ I    Q†  ]            Eₙ = √(mₐ²+s²)/a.
        [   Q     mₐ I ]

* **Fixed fork.** Keeping χ and g per count fixed gives mₐ = M.
  The rest reading M/a diverges. Subtracting it leaves recoil
  s² / (a (√(M²+s²)+M)), which vanishes for fixed k. Any common
  time unit keeping the neutral speed finite and nonzero scales
  the duration of a count proportionally to a. It has the same
  obstruction. This argument leaves effective motion at a fixed
  resolution open.
* **Changed fork.** Price each electric square at χ/n per count
  and use 15n links. This preserves the trunk balance and gives
  mₐ = a M. Keep the neutral transfers unchanged. The coarsest
  contact cannot select between these refinements. At n = 2
  the proposed local zero-flux odd rate is .4867390906 instead
  of .4734901937. A new measurement on the finer contact would
  decide this pair of hypotheses. Neither n nor the new trunk
  size represents a measured sphere level. The correspondence
  between the clocks across settings is supplied.

## Error and survival of the charged line

Fix |k| ≤ K. From sin² x ≤ x², the second moment and
|sin x − x| ≤ |x|³/6,

    0 ≤ r ≤ a² c K²/2,       |v − a c k| ≤ a³ c K³/6.

For the second bound take the projection onto any unit vector u,
use |d·k|² ≤ K² on two powers and apply weighted Cauchy to
|u·d| |k·d|. The same argument gives |v| ≤ a c |k|.
The contribution of r²/a² to the error in s²/a² is nonnegative
and at most a²c²K⁴/4. The contribution from v is nonpositive
and at worst −a²c²K⁴/3. Rationalizing the difference yields
for the changed fork

    E = √(M²+c²|k|²),      |Eₙ − E| ≤ δ = a² c² K⁴/(6M).

The filled reference occupies the lower modes. Try to add at
seat B and compare with a parked charge. The empty-band projector
is (I+h/(a Eₙ))/2. Its B block is Zₙ I with
Zₙ = (1+M/Eₙ)/2 ≥ 1/2. With every failed load retained the return
amplitude at interval T is Zₙ exp(−i T Eₙ). The replay checks
this expression against the full and parked occupation histories,
including the vacancy price. The amplitude error against the
limit is at most (|T|+1/(2M)) δ by differentiation. This carries
through integration against any normalized packet in the band.
For a fixed square-integrable packet first truncate the common
momentum tail, whose probability bounds each omitted contribution,
then take the limit on the remaining band.

At fixed k the positive addition spectral measure thus has a
single atom of nonvanishing weight, with a persistent oscillation.
A packet can spread while this line survives. In the free model
a sector with the same unit charge and an extra particle and hole
costs at least 3M. For K = 3/16 even E(K)+δ at n = 1 is below
.03933, below 3M. This isolation concerns the declared free charged
modes. Coupling to other excitations, in particular gapless neutral
radiation, is outside the calculation. The tag furnishes a spinor
representation by construction. The continuum estimate neither
identifies this charge as an electron nor measures a laboratory
rest energy.

At k = (1,−2,2)/16 both homes compare two quadratures at T = 46.
The limiting prediction is .03916641910 radians per interval.
The finite predictions below include the change of clock unit.

| n | Fixed frequency | Changed frequency | Changed B weight |
| ---: | ---: | ---: | ---: |
| 1 | .03920290 | .03920290 | .854282 |
| 32 | .88931764 | .03916645 | .854612 |

The test covers three axial settings and the mixed setting,
six divisions and both prices. At n = 32 on the mixed setting
the allowed error per changed quadrature including counts is
.00001854. These are comparisons to a derived response within a
specified construction. The simulation uses no empirical mass.
