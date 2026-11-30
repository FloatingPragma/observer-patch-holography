# Complete work on a metered hold controller

At both keyed separations, an independently clocked battery pays exactly the change in the two held material readings. The coherent and copied pair draw equal mean matter work. A supplied shared switch can nevertheless charge the coherent arm half a rung more than the copied arm while preserving each arm's matter and cooldown laws. An independent fixed-cost switch produces the same matter readings and cancels in the paired work comparison. The extra debit therefore measures an intervention on the controller. It takes a read on the original drive to determine that drive's cost. [Design](DESIGN.md) · [Complete count banks](records.json)

## Commissioned battery on the archived appointments

Use the sweep-48 upper event, the source port 11 and center ports 1 and 9. The existing keyed echoes give 2 and 3 half-return ticks at those placements. The distant arm keeps the sweep-54 move and captures seven eighths of its offered placements. The two observers read the cumulative local turns following the archived sign words at holds of 0, 128 and 512 sweeps. The two repeated station banks each include 2⁴² starts and retain every commissioning stop. [Pair enrollment and keyed distances](../ranged_extraction/README.md) · [Fixed-tape held measurements](../held_work/README.md)

The common battery starts at rung 4 with the admitted pair at one total rung. The commissioned drive realizes each rotation in the block of nine pair labels with common total rung 5. It deposits the change on the battery, which can also receive work. The direct block check verifies that composing the two lifted endpoint rotations gives the lift of the posted product. On separate copies, reversing the commanded hold with its work meter unobserved restores the admitted material and battery. When observers read the battery and cold stores, they verify the path identity

$$
B_{\mathrm{start}}-B_{\mathrm{end}}
= R_{\mathrm{cold}}+R_{\mathrm{residual}}-1
$$

in matter rungs. All nine joint energy probabilities agree with independent bare-tape counts. The common mean debits in matter rungs are 0, 1.17622 and 1.15073 at two ticks and 0, 1.35023 and 1.57154 at three ticks. The drive reproduces these energy records. A sharp battery can separate distinct total energies, so the reversal and the sharp energy reads use separate ensembles. [Battery block and count checks](__main__.py) · [Finite budget implications](HeldDriveWork.lean)

## Independent test of the controller cost

At entry, place a reserve and a dump at one and zero rungs on a second clock. The supplied paired switch exchanges these readings when the pair passes the trace projector. The coherent pair always passes, the copied preparation passes half the time, and the orthogonal phase-reversed pair always fails. Both switched and unswitched work labels are retained. The switch conserves the reserve-plus-dump reading exactly on all paths. It preserves the unread source density in all three preparations. As controls, an inactive switch draws zero and an unconditional switch draws one rung in either preparation. The subsequent matter drive, cooldown and sign payments keep their exact prior law for each input.

| Paired switch policy | Coherent-minus-copy debit with cold signs recovered | Coherent-minus-copy debit with cold signs dumped |
| --- | ---: | ---: |
| Parked | [−0.00358, +0.00358] | [−0.00841, +0.00841] |
| Fixed cost | [−0.00360, +0.00360] | [−0.00813, +0.00818] |
| Trace-conditioned cost | [+0.13910, +0.14643] | [+0.13426, +0.15116] |

These are outward-rounded envelopes over holds, ranges and both stations in radians per comparison period. The reductions propagate the simultaneous count allowances and both independent Ramsey clock intervals. The exact contribution of the trace-conditioned cost is half a switch rung, about 0.14280 radians per comparison period. The cost is positive when a rung goes to the declared dump. It cancels in the energy equation that includes reserve and dump together. Terminal material records alone cannot distinguish the supplied drive budgets. [Joined energy and controller records](records.json) · [Independent count reduction](verify.py)

The separate exact-centre plate on the held half and on a neutral stock gives the same two response probabilities, about 0.25000 and 0.06699, in both placements. The commissioned trace-pair projector identifies an orbital correlation. It supplies no distinct colour-centre reading on that pair and no cost of the native archived drive. Inferring a string tension needs a centre calibration that distinguishes the enrolled source from the blank, measured native interaction and drive work, and physical distance on the same preparation.

From the repository root:

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_22.held_drive_work
python3 -B model/candidate_laws/mamenas_visser/openwave/row_22/held_drive_work/verify.py
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_22/held_drive_work/HeldDriveWork.lean)
~~~
