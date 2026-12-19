# Do unforced Arc pairs have an equilibrium price?

**2a · The opening and first minimum disagree with a common
equilibrium in the [tested class](../../../PAIR_INVENTORY.md)
on every level 2 to 4 settlement.** Even allowing a separate
signed bias on every seam, a stationary contact rule at the
preparation ratio fails the comparison on all four level 4 runs.
Unison Arc is the reference law. The final law is open.

[Reader](inventory.py) · [Manifest checks](archive.py)
· [Control on the shared pulse journal](test_inventory.py)

## 1 · What enters the count

Use the [20 unforced settlements](README.md#1--what-enters-the-comparison).
Receiver 0 compares with the last home on each level. The readers
check both deliveries, the run digests and the identical load
records in the pulse preparation. Use the unforced copy once,
through the first write without a removable pair. Each write
contains three local contacts. No elapsed time enters the test.

| Run | Q | Initial pairs | Writes | Stationary p bound | R excluded through, zero bias | Free bias |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| L0-1801 | -1 | 3 | 6 | 6.178e-1 | 0 | 0 |
| L0-2801 | -1 | 3 | 2 | 4.002e-1 | 0 | 0 |
| L0-3801 | -1 | 4 | 5 | 2.547e-1 | 1 | 0 |
| L0-41001 | 1 | 3 | 3 | 4.700e-1 | 0 | 0 |
| L1-1802 | 0 | 12 | 61 | 1.588e-3 | 91 | 0 |
| L1-2802 | 9 | 10 | 3 | 1.062e-2 | 1 | 0 |
| L1-3802 | -12 | 3 | 5 | 8.531e-1 | 0 | 0 |
| L1-41002 | 7 | 5 | 7 | 3.293e-1 | 3 | 0 |
| L2-1803 | -6 | 47 | 65 | 1.537e-13 | 393 | 0 |
| L2-2803 | -8 | 42 | 65 | 2.096e-11 | 348 | 0 |
| L2-3803 | -3 | 43 | 134 | 1.200e-12 | 717 | 0 |
| L2-41003 | 1 | 54 | 93 | 8.369e-18 | 651 | 0 |
| L3-1804 | -14 | 184 | 220 | 2.091e-56 | 5296 | 234 |
| L3-2804 | -27 | 169 | 98 | 6.347e-48 | 2115 | 76 |
| L3-3804 | 14 | 175 | 167 | 4.459e-53 | 3841 | 0 |
| L3-41004 | -14 | 169 | 388 | 1.156e-50 | 8902 | 310 |
| L4-1805 | -37 | 703 | 638 | 4.952e-222 | 60778 | 2648 |
| L4-2805 | 32 | 711 | 1073 | 7.455e-227 | 103429 | 5069 |
| L4-3805 | 5 | 736 | 2025 | 1.177e-252 | 205278 | 9156 |
| L4-41005 | 18 | 743 | 1218 | 2.983e-246 | 125135 | 3754 |

## 2a · Cases the readings leave open

Every p bound uses one opening and one stop. Several small
spheres give little constraint. The last two columns test
stationarity of each contact separately from the opening model.
They report a common ratio bound for the settlement, at a log
threshold of seven. A zero gives no exclusion even at one.
On level 2, none reaches threshold for R equal to 25 under
arbitrary fixed seam bias. On level 3, 3804 remains inconclusive.
On level 4 the four lower log scores exceed 64 individually.
No combination across settlements is needed.

The numbers constrain these two equilibrium interpretations.
One-way repair can carry away pairs without any fixed reservoir
price. A rest energy and the conversion to a physical unit would
require another measurement.

With the [two archived releases](README.md) under ROOT, run

~~~sh
python -m model.candidate_laws.unison.round_screen.spectra.identification.inventory ROOT
~~~
