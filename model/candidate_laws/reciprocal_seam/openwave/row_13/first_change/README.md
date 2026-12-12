# How many seam readings must a charge transfer change?

**[All radiation occupations](../radiation_exchange/PROOF.md)** · On this chart exact isolated work fixes the steady price and every line count. Under the same inventory and operation assumptions the radiation allowance for the prohibited patterns drops to zero. The permitted splits remain.

**Four with a store. Five or six without one.** A lone exchange of two different charges would need at least 101 of the 105 fluxes to change. An operation on disjoint contacts cannot start a charge change from these openings. The four-seam alternative requires overlapping contacts in one operation.

Use the 81 N and 81 P assignments of [OW-13](../uniform_source/README.md) and both 810-pattern openings of [OW-14](../../row_14/separated_clock/README.md) on the original path with companion 78. Both preparation duties have the same support. Keep the six colours, two uppers and two lowers. The mounted Level 1 graph is from release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The gates are calculated alternatives.

[Search](minimum.py) · [Receipt](result.json) · [Independent checks and controls](test_minimum.py)

## What is counted

As in [the barrier test](../free_barrier/README.md), require each operation to commute with the c5 energy H plus the energy of a separate auxiliary store. The store can have any spectrum but cannot supply matter or change the energy definition. Count the fixed support of seams on which the operation need not commute with the electric flux. Intermediate steps of a compound operation count together. These requirements go beyond equality of two mean prices and are extra conditions on alternatives. The law does not impose them on ordinary bookings.

An untouched flux's gradient component is untouched too. Conjugate the flux by the energy unitary group. Average the identity and the half-turn for each positive frequency successively. Every term commutes with the operation. This leaves the gradient, since the separate store commutes with the flux. This uses the energy spectrum algebraically without identifying its conjugation parameter with time. No intermediate meter is needed. Hence any nonzero transition between charges q and q′ requires access to the support of

    f = Dᵀ G (q′−q),

where D is the signed incidence and G the grounded Laplacian inverse. This obstruction is independent of radiation. A sequence cannot start changing charge unless a first change is possible. Prior neutral rearrangements are allowed.

## Exact results

| Family | Nonempty matching choices rejected | Four seams costing 1/18 | Four seams yielding 1/18 | Five seams at zero price |
| --- | ---: | ---: | ---: | ---: |
| 13 N | 42,471 | 36 | 0 | 7 |
| 13 P | 82,531 | 12 | 0 | 8 |
| 14 N | 1,374,504 | 84 | 48 | 0 |
| 14 P | 2,611,380 | 42 | 33 | 0 |

Entries count pattern and transition pairs. A pattern can permit multiple changes. The receipt's distinct word count pools widths four and five. There is no change on one to three seams. The 13 matching and five-seam results reproduce earlier checks.

* **Disjoint contacts.** Each pair keeps its charge sum. With allowed readings 0,+1,−3 in thirds the only charge change is an exchange. Each resulting seam current is fixed. Every nonempty candidate gives a nonzero integer linear combination of face circulations and therefore cannot be a gradient.
* **Two sites anywhere.** A charge transposition has gradient proportional to the difference between two columns of DᵀG. Among 3,160 pairs the only supports under 101 are the four bridges and the route 0–16–12. All their endpoints have zero charge on these launches. Transfer on 6–9 requires exactly 101 gradient entries to change. The complete stationary prices before and after an unequal transposition are never equal on any family. The receipt gives exact least gaps.
* **All overlaps.** A gradient has zero face circulation. Its nonzero seams form a circulation on the dual multigraph. Orient by signs. Each edge lies on a simple directed cycle, including loops for bridges and parallel pairs. Enumerate every union of such cycles with at most five edges. There are 4, 35, 255, 1,510 and 9,423 candidate supports by width. For each S only its endpoints T can have different charges. Try every redistribution on T with the original numbers of +1 and −3. With U the incidence restricted to T and S and R the corresponding restriction of DᵀG, the new and old vectors must have equal image under I−UR. Recompute all 105 entries for every survivor and require exactly S. An independent test checks all supports through width three by fundamental cuts of a spanning tree.

## Why the store must take the exact shift

Every possible gradient support through width five in the table is a tree of diameter three. Even one extra seam beside a width-four move cannot close a cycle since the graph has girth five. Thus any allowed support of at most five seams admitting one of these changes is a forest. The test checks the attaining list against the complete counts.

Outside that support both total and gradient flux commute with the operation. Their difference, transverse electric flux, therefore commutes there too. The transverse field is divergence-free as an operator. Use the leaf equations successively on the forest to express every remaining transverse electric component in terms of exterior ones. The operation commutes with the whole transverse electric field. Conjugation by the total energy supplies its other quadrature in each positive-frequency mode, so the transverse energy is preserved too. This argument uses strong commutation on the oscillator representation and a fixed constant magnetic component. A charge transition needs the exact opposite shift in the store, even with input radiation.

## A live gate and two controls

Take potential φ equal to +1 at 11, −1 at 8 and zero elsewhere. On (4,8,9,10,11) exchange charge pattern (0,0,1,1,−3) with (1,−3,0,0,1). Carry all labels by a fixed permutation on the four-edge tree. The test composes enrolled swaps and checks every signed translation and its inverse. The net shift is exactly the potential gradient. The field work changes by

    [2 qᵀφ + ‖Dᵀφ‖²]/18 .

Here it is +1/18. Exchange the two local patterns and the corresponding store levels by a reversible block with identity elsewhere. The internal swaps need not conserve energy separately. The receipt includes the other centres, such as 20 and 23 for 13 P. On 14 the opposite transfers from lower 38 to 39 or 77 can charge a store starting empty. An accepting level is required.

Without a store five seams suffice on 13. On 14 use φ at 10 and 33, translating (10,11,36) to (33,35,74) through 13 at zero cost on 108 N and 54 P patterns. This attains six, and the forest argument excludes fewer. These are minima over each family for a first charged change. No assertion of autonomous transport follows.

* **Live bridge.** Prepare the 14 P lower companion at 12 instead of 78. A single exchange on 12–16 now deposits 1/2 in a store. Placement matters.
* **Neutral bypass.** On 14 N pattern 18 move upper 11 along 8,4,7. On 14 P pattern 0 move upper 10 along 13,33,74. In each case the originally connected nine become two pieces while all three transported triples stay connected individually and retain their signed sums. These are sharp comparisons. No persistence of joint interference, binding or mass ordering follows.

## Reproduce

From the research root in the model environment, set d to this directory. Omit the archive flag for the pinned local comparison.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_13/first_change
PYTHONPATH=. python3 -B "$d/minimum.py" --archive
PYTHONPATH=. python3 -B -m unittest discover -s "$d" -v
~~~
