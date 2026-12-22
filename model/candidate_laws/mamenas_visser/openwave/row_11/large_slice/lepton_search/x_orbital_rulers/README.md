# Two orbital rulers on the same X route

The archived clear and marked turns independently reconstruct three
coordinates at each port. With the same near side set to one unit, the
two reconstructions give disjoint distances to both further ports on
the held X route. Both predict the independently measured turn at the
route's exit seam. The finite common-scale implication therefore excludes
transferring both orbital rulers to one physical displacement on this route.

## Read the native turns with the exit held out

The preparation uses row 6,396,870 and its authenticated companion
6,396,871 of the 10M Mamenas–Visser run. The replay verifies 1,488
archived comparison bits and 240 terminal bits. The native settings come
from the archived signs at sweeps 1, 2 and 1000. For each sector, the
observer reads all nine signed spin correlations on separately supplied
probe and reference stocks. The recorded signs reconstruct the full
turn, including its oriented axis. No port coordinates enter the
decoder. [Independent spin-pair instrument](../../../../row_03/clock_standard/)

Use the two most separated nonzero registered contrasts on each of
27 eligible seams. The angle-axis vector on an oriented seam has the
form $s A_{ab}+s^2 B_{ab}$ in contrast $s$. Linear elimination gives
$A_{ab}$ from the two independently measured turns. The local generator
law identifies that linear coefficient with the sum of the two endpoint
vectors. The registered incidence solves these sums separately for the
clear and marked stocks. The X owner's postings with two eligible
contrasts have rank 11 and miss the opposite port entirely. Adding the
authenticated companion postings gives rank 12 even with the exit seam
10–11 held out. The companion calibration uses the same registered
internal turn law. [Native generator and booked contrast](../../../../../SPEC.md#a-booked-seam)

At 10–11 both stations measure the native turn directly in two withheld
settings. These are byte 0x18 on the X owner's sweep 1000 and byte 0xeb
on the companion's sweep 1. The independent forecast uses the sums and
cross products of the previously inferred endpoint vectors. All eight
sector and station checks cover the observed vector, and the largest
forecast-to-observed difference is below 0.000230 radians.

## Compare the lengths on the tagged route

In each orbital ruler independently, set the 8–9 separation to one.
The simultaneous 99% counting bands across both stations then give

- 8–10, clear [1.30696, 2.00967] and marked [0.41750, 0.86906].
- 8–11, clear [1.58351, 2.30318] and marked [0.93981, 1.47085].

The intervals propagate the signed spin counts through the angle-axis
read, the two-contrast elimination, the incidence inverse and the near
side normalization. Within a declared orbital ruler these are distances
between recovered generator vectors. They give a different set of
readings from integer relay hops. If two constant scales defined a common
physical ruler, equality on the side 8–9 would force equality of each
normalized long distance. Neither long comparison allows that equality.
[Finite contrast inversion and common-scale implication](OrbitalRulers.lean)

The preceding transport receipt still identifies the original X reaching
port 11 through 8→6→10→11 and 8→7→10→11 on the retained comparisons.
It records a distinct signed current for each route, unchanged local
clear and marked rung sums, and a supplied static electric increment of
5/4 in its field units. This experiment appends independently sampled
rotation comparisons rather than a motion-energy measurement. An
operational identification of a physical displacement ruler on the moving
X and a motion-dependent energy increment remain open.
[Joined tag, signed current and work evidence](../x_extended_rod/receipt.json) ·
[Finite mass-shell premise](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean)

## Replay

From the RER root, verify the [receipt](receipt.json) without rewriting it.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lepton_search.x_orbital_rulers
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/lepton_search/x_orbital_rulers/OrbitalRulers.lean)
```
