# Can two source settings launch independent signals after the charges return?

**Yes, if the receivers can already distinguish the settings during preparation.**
On the charged patch at 77348–77458, moving two charges, waiting one free comparison
and moving them back restores every stock. The two receivers distinguish independent
changes both at release and one comparison later. If preparation has to be silent
and every owner regains its charge, the whole exterior electric and magnetic
history has **only one independent component** on this aperture.

[Design and known inputs](DESIGN.md) · [Reader](read.py) · [Records](record.json) ·
[Checks](test_pilot.py) · [Scalar proof](Silence.lean) · [Flight test](../../../local/FLIGHT.md)

## What the two receivers compare

Use [77348–77458, shot 0](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/77348-77458/0),
release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The addresses and openings come from this archive. These are simulated
follow-ups on the [charged and primed preparation](../../README.md).
The 13 internal contacts, the two receivers and their orientations are
[checked independently of the new settings](../README.md). All rows use
matched copies. Compare exact signed field differences from idle in the
stored orientation of tap 23 at **1360241240** and tap 37 at **1360241544**.
Tap 23 has the opposite orientation to the original reply trigger.
Leave both receivers passive. Appointments for these owners match under
[c3](../../../../../../../SPEC.md#declared-construction). Each participating
observer counts free comparisons on its continuing record. Park the field
during the [full exchanges](../../../../../../../electric.py).

### Move, wait and undo

Exchange at tap 6 (1360241572 to 1360241575), tap 7 (1360241573 to
1360241594), or both. The two pairs are disjoint. Their initial writes are
−4 and −3 in charge thirds. After one free comparison, undo in reverse
order. Read again on the next comparison. Each owner checks its original
label and charge at release. The undo writes only inside. Thus the first
column of readings is also available **before** the undo.

| Launch | Taps 23, 37 at release | Taps 23, 37 one comparison later |
|---|---|---|
| 6 | 4/9, 0 | 280/513, 4/1539 |
| 7 | −1/57, −1/57 | −470/9747, −49/3249 |
| Both | 73/171, −1/57 | 4850/9747, −365/29241 |
| Determinant from singles | −4/513 | −6400/789507 |

The separate readings predict the mixed one by addition. Both determinants
stay negative for errors strictly below 1/342 on each reported difference.
For a two-by-two matrix the absolute determinant error is bounded by
the sum of absolute entries times the error plus twice its square.

Immediate undo is blank. Delaying both writes by one comparison delays
the first mark and leaves the two charge transfers outstanding. Keeping
both writes in place gives 9011/9747 and −878/29241 on the second reading.
Adding tap 4 to 6 and 7 and undoing all three leaves the same exterior
history as 7 alone. The tested fields outside the small chart do not
need a boundary condition. The first change uses faces 0 through 3.
Every link incident to them is covered, so their first electric changes
also determine the two listeners' next readings. The independent
calculation uses K = −C A⁻¹ Cᵀ/9 on just these links. For initial
write e the exterior sees K e and, after undo, (2K + K²)e.

### A launch with a quiet preparation

Wait on an idle copy. Before the next free comparison, run either
ten-exchange word, reading each index as a tap in the stored chart.

| Rim | Tap order | At release | First free reading |
|---|---|---|---|
| 77348 | 3 5 4 1 2 0 2 1 4 5 | 0, 0 | −14/171, 5/171 |
| 77458 | 7 10 11 9 11 10 7 6 8 6 | 0, 0 | −14/171, 5/171 |
| Both | First then second | 0, 0 | −28/171, 10/171 |
| Opposite | First then reversed second | 0, 0 | 0, 0 |

Each word exchanges two labels differing by one charge third along
one arc and returns them along the other arc, restoring every intermediate
label. Every link around the rim gets +1. The opposite pair writes
+1 and −1 at taps 4 and 6, despite leaving both outside readings zero.

## Why the restriction holds for any number of preparatory waits

Use only internal sharp exchanges, any parked intervals and the registered
free steps on this fixed chart. Start with zero field differences. Require
no difference at the two listeners after **every** preparatory step and
equal charges at **each** owner on release. The same argument compares
two nonblank preparations with equal records. After release use free
evolution with no further booking. It suffices to track differences.

1. **The two listeners monitor all leaks in this class.** Index the rim faces
   by 0 and 1. Their only neighbours are 2 (77339, area 19) and 3 (77352,
   area 1). Tap 23 borders 2 and 3. Tap 37 borders 2 and 5. Before a first
   leak the exterior links are quiet and face 5 stays quiet. Thus the next
   readings are (B₂ − B₃)/3 and B₂/3. If both vanish, the shared magnetic
   differences B₂ and B₃ vanish, all exterior links stay quiet, and the
   argument repeats. Total magnetic flux is conserved by the opposed face
   signs on each link. The remaining two equal-area faces have opposite
   magnetic differences.
2. **An exact silence test has a finite margin.** Each parked write is an
   integer. During silent steps the free electric increments are uniform
   and opposite on the rims. Their sums into the two shared faces vanish,
   since each rim meets face 2 five times and face 3 once. At the first
   leak B₂ is therefore an integer multiple of 1/57 and B₃ a multiple
   of 1/3. A nonzero reading has magnitude at least 1/171. Exchanging
   on tap 3 attains that bound. A threshold of 1/342 on the absolute
   differences works for strict errors below 1/342 at every comparison.
   This is a resolution requirement on sharp paired differences. Averages
   of different launches or coherent source controls need their own test.
3. **Only two electric turns can remain inside.** Gauss balance of the
   changes gives zero divergence from equal owner charges. The two
   directed six-link rims are connected only by tap 39. Sum the owner
   equations over one rim. The bridge carries zero change. Each rim
   therefore has one constant electric difference, p or q. The first
   exterior readings are (−14/171, 5/171) times p + q.
4. **Only their sum escapes.** For p + q = 0 the two rim contributions
   to both shared faces cancel at every free step. On either rim with
   electric difference a and magnetic difference c the update is
   c′ = c − 2a and a′ = a + c′/3. Opposite pairs stay opposite.
   Subtracting p + q copies of the first rim reduces any admitted
   difference to such a pair. By linearity the entire exterior response
   is proportional to that one rim's history.

[Lean](Silence.lean) checks the local silence implication, the twelve
divergence equations, the two readings and the opposite-rim recurrence.
In the divergence check the first list of taps is 2, 0, 3, 5, 4, 1,
the second 7, 10, 11, 9, 6, 8, and the bridge 39 points from the second
to the first. Incidence, the induction over preparation, resolution and
the physical interpretation are separate arguments.

## Do the two components give a ray angle?

For the first parked unit turn the reconstructed magnetic differences
B₂, B₃ are 5/57 and 1/3. Replacing all area weights by their squares
changes their ratio from 5/19 to 5/361 while keeping the two rims
equivalent. The restriction to one component survives. It follows
from the aperture and preparation, with no credit for emergence of a
preferred angle.

One can also compare signed energy flow. Use the symmetric share
of electric energy in [the local balance law](../../../../../../../../../../Lean/Screen/LocalEnergyBalance.lean).
That proof concerns a different complex. On this weighted chart put
a quarter of each incident squared electric difference on each face
and add A Bₙ Bₙ₊₁/2 there. The magnetic contribution changes by
−h Bₙ₊₁ times the oriented sum of mean electric differences, from
the two consecutive magnetic updates. The electric contribution
changes by half that mean electric difference times h times the
magnetic difference across each link, with the link orientation.
Their sum gives the negative of the outward integrated transfer
h(Eₙ + Eₙ₊₁)(B_left + B_right)/4 per link in stored orientation.
This is the quadratic energy of the difference signal before division
by κ. Work against an absolute background can have a separate cross term.

The first signed transfers at 23 and 37 are −28/9747 and 25/116964,
a ratio of −336/25. Their signs differ. They are fluxes **between
faces**, with a chosen energy share. They do not specify two orthogonal
components of a momentum. Likewise varying the mixture of the two
open launches varies the field readings but also changes the source
or its preparatory record. Polarization, source mixing and different
bearings are unresolved by this comparison. The timing theorem requires
direct tagged rays and calibrated angles. This restriction covers one
aperture and one class of localized launches. It imposes no silent
preparation requirement on OW-28 itself.

## Replay

From the research root use Python, NumPy and pytest. Omit `--full` for
the offline replay.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.capacitor.echo.direction.pilot
d=model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/capacitor/echo/direction/pilot
python3 -B -m "$m.read" --verify --full
python3 -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Silence.lean")
~~~
