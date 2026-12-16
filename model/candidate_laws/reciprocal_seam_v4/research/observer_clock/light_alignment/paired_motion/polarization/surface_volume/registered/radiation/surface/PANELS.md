# What can distant holders learn about a live transfer?

**Each exterior panel can recover the final AB charge
change from one visit. The integrated current is tied
with an unreported first pulse on AB.** Even pooling
all 72 readings cannot separate those two contributions
without another constraint. Both the flat and layered
extensions reproduce the complete exterior response
through the visit.

[Native support](../../../../../../../../../openwave/row_26/q_exterior.md) ·
[Four sharp outcomes](../../../../../../../../../openwave/row_26/q_snapshot.md) ·
[Current readers](panels.py) · [Checks](test_panels.py)

## Which visit and which surface?

Keep the [Level 202 preparation](README.md), DE background,
all four sharp closures, run digest and observer addresses.
The [exterior extract](../../../../../../../../../openwave/row_26/q_exterior.json)
has SHA-256
`5ff6cc5121c765b97fd6f50d5aef62667e1a4606b3e97dde150682a2378ed1c1`.
Together with the 545 central rows it supplies 1,182
triangles, 650 vertices, 1,831 distinct links and
222 absent links. The 329 complete faces have total
area 531. The two groups in that extract read their
own 36 signed links at field write eleven. The 62 and
67 holders have no member in common. Match the launch
and each holder's count. The signed contrasts refer
to the handoff on the same charging experiment.
Use fresh copies if estimates of means are needed.

As in the [live comparison](LIVE.md), allow only AB to
exchange in the first interval and then park. Subtract
the matched parked run on the same closure. Start the
count at this live interval. The test allows an
additional unknown permanent electric offset on CD
and arbitrary differences of the nine phase pulses
at each of the first three writes. If a separate
unknown AB offset is admitted, the recovered final
change includes that offset. A pulse affecting the
exchange can change the current being inferred.

## One visit determines a signed mean

Let B be the native [response matrix](../../../../../../../../../openwave/row_26/q_snapshot.py)
at write eleven. The 27 phase columns use the prescribed
pulses in date order. The final two columns correspond
to permanent changes +4 on AB and −4 on CD. For an
arbitrary signed final AB current n and integrated
current t, the live mean differs from the step of
size n by a first phase of (t−n)/54 on AB. Indeed
the electric and face differences from the complete
step are (n−t)D e and (n−t)A⁻¹Ce/9, exactly that
phase in the native convention. Subsequent writes
are free and linear. Thus the panel reads Bx with
x₂₈ = n/4 in one-based numbering and x₂ containing
the added phase.

A change δ in t and a change −δ/54 in the unreported
first AB phase leave the whole free follow-up identical
at the level of means. This is a degeneracy of the
observation map. Two proposed exchange laws whose
own controls fix these quantities may have further
predictions. The local inverse in [the quiet pilot
comparison](LIVE.md) assumes the other differential
pulses have been accounted for.

For each panel separately and then their union let
h be four times basis vector 28. Select 29 entries I,
solve Bᵢᵀ w = h on those rows and put zero elsewhere.
The [reader](panels.py) exposes the row indices and
the rational weights. A linear program suggests the
support. Exact solves verify both interpolation and
the bound below. Measure wᵀy. If the error of **each
input difference** is at most ε, the error is at most
ε‖w‖₁.

| Available links | Gain ‖w‖₁ | Radius for ε = 5 × 10⁻⁹ |
| --- | ---: | ---: |
| Panel 0 | 106.693190 or less | 5.34 × 10⁻⁷ |
| Panel 1 | 1599.779572 or less | 8.00 × 10⁻⁶ |
| Pooled | 75.803838 or less | 3.80 × 10⁻⁷ |

These gains are optimal on the real linear family with
unrestricted nuisance amplitudes. Solve Bᵢ v = sign w.
The calculation checks ‖Bv‖∞ = 1 and hᵀv = ‖w‖₁.
At x ± εv the same observed vector Bx is admissible,
and the two target values differ by 2ε‖w‖₁. Thus even
a nonlinear reader cannot improve the worst absolute
error on this family. Restricting to sharp alternatives,
a specified noise law or constrained dwell profiles
can change the optimum.

At this assumed precision the interval centred on the
exact simulated n excludes zero for all twelve
[Gaussian cases](LIVE.md) on panel 0. Panel 1 leaves
zero in the interval for BC at width 30. Its signal is
about −4.97 × 10⁻⁶. These radii apply to mean data,
with no demonstrated trial cost. Sign recovery for
every possible noisy input requires the corresponding
two-radius margin.

## Does this select the volume?

Keep every additional row in both extensions. A direct
propagation on side 48 reproduces the 72 by 29 native
response through write eleven with maximum entry
difference below 10⁻¹² on both. The [support proof](../../../../../../../../../openwave/row_26/q_exterior.md#support-proof)
explains why. The short comparison cannot decide how
the surface continues.

The same gate holders can separate these two prescribed
continuations by [late electric returns](README.md)
on clean launches. At v = 1/256 the positive-rate
resolvent calculations on side 48 give

| Extension | Addition | Withdrawal | Joint |
| --- | ---: | ---: | ---: |
| Plate | .119571 | .095744 | .263168 |
| Layered | .104153 | .086110 | .214486 |

The integer [dipole certificate](LINE.md#a-finite-certificate-for-d)
on a square of side 64 with all 222 missing links
gives d₁ < −.38, d₁ < −.21 and d₁ < −.60, respectively.
The proof of line loss in the thermal flat extension
therefore survives the larger support. The shared
layered exterior retains its finite-change proof.
This compares two supplied field completions. Neither
the remote charge estimate nor the short agreement
selects a particle species or calibrates its energy.
