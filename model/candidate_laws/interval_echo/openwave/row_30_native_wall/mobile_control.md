# What changes when the wall keeps moving

The native and changed releases both transmit a phase-sensitive wall signal. Only the native release agrees with the independently fixed low-wave reference and its finite correction. At each length the changed release misses two held frequency increments even when the first frequency is freely aligned. The count records therefore distinguish a change in shape as well as a gap shift. [Exact control terms](MOBILE_CONTROL_PROTOCOL.md) · [Complete records](mobile_control.json)

## One local change to the release

An unlike exchange toggles its two flanking equal-neighbour bits. If one is set, the number of walls is unchanged. Otherwise the exchange creates or removes two walls. Suppressing only the latter off-diagonal terms leaves a Hermitian generator on the full original load alphabet. It leaves all diagonal terms, the exposed route, boundary arrangements, stock and preparation controls in place. Equality of neighboring loads is invariant under the route symmetries and load complementation. The count gate uses only those equalities. The separate isolated-contact and clock banks are identical inputs to both releases.

The changed generator's one-wall block has every original adjacent wall hop. Its zero-wall reference is a single closed word. For mode index $i=1,\ldots,n+1$, its one-wall block has the mode angle $q_i=i\pi/(n+2)$ and the relative frequency $C-2J\cos q_i$. These formulas are a calculation of the changed generator. The observers separately read frequency and wave number from their count banks. The time scout selects line bands before the spatial read. The receiver retains both refusals and the unpaired and other-wall outcomes. A full-stock comparison on four, six and eight dimers checks every changed contact against its native counterpart. The local flank identity gives exact block closure on the longer paths. The full native release uses its separate residual and omitted-word certificate. [Changed generator and reader](mobile_control.py) · [Native length bound](length_bound.md)

The direct motion preparation uses the two opposite quarter phases of one central adjacent wall pair. Under an isolated dimer contact the selected two words have the same diagonal and the exchange magnitude $J$. That two-word evolution implements the two relative phases before release. At wait four, observers compare the probability of an equal-neighbour record three steps from the lower launch address, over all original starts. The changed model's reducing block gives this probability directly. The native calculation bounds the contribution of every omitted higher-wall component through the full high-band projection error.

| Dimers | Release | Resolved lines | Low frequencies outside the native corrected prediction | Held increments outside the native prediction after aligning the first line | Higher lines outside the uncorrected native KG prediction | Remote sign contrast at wait four |
| ---: | --- | ---: | ---: | ---: | ---: | --- |
| 18 | Native | 19 | 0 of 3 | 0 of 2 | 16 of 16 | [0.18048, 0.42881] |
| 18 | Wall count held | 19 | 3 of 3 | 2 of 2 | 16 of 16 | [0.3132736, 0.3132769] |
| 20 | Native | 21 | 0 of 3 | 0 of 2 | 18 of 18 | [0.15992, 0.44521] |
| 20 | Wall count held | 21 | 3 of 3 | 2 of 2 | 18 of 18 | [0.3132736, 0.3132768] |

The original bare cosine lies outside all 40 native line intervals and intersects all 40 changed line intervals. The closed changed branch supports a separate lower-order expansion from its own gap and curvature. Its failures in the table concern the independently fixed native reference. For instance, on 18 dimers its second increment from the first line lies in [0.03661456, 0.03664886], while the native prediction for that measured wave-number pair lies in [0.03750760, 0.03760200]. The independent unlike-phase and exchange readouts set these predictions. Subtracting the first-frequency forecast leaves no fitted constant in the increment. The certified native boundary and higher-order intervals are carried through both endpoints.

## What the longer band rules out

A separate raw reader decodes every spatial matching and temporal quadrature without importing the generator, the acquisition, the author reader or the spectral package. It enumerates possible clock windings by interval intersection. The lowest, middle and highest lines give nonintersecting secants of squared frequency against squared wave number in every arm. For the native 18-dimer bank the consecutive intervals are [26.15519, 26.28260] and [9.90852, 10.07893]. On 20 dimers they are [26.15369, 26.31698] and [9.75729, 10.00202]. This excludes any one exact uncorrected affine square relation on those three records in the declared clock zero. The evidence retains the distinction between an exact broad-band equation and the earlier corrected low-wave bound. [Independent count and secant reader](mobile_control_audit.py)

The held address bank also checks the observed standing profile. At the phase read from the two fringe banks, the largest differences from the normalized squared-sine profile among the three low lines are 0.001048 on 18 dimers and 0.000919 on 20 dimers. The largest differences over the whole native bands are 0.002351 and 0.002234. Across both changed bands the difference stays below 0.00000679. These descriptive residuals use the measured phase centers and the separate held address counts.

Allowing a common additive clock-frequency offset also fails across the broader band. For four ordered lines, measure $D_i=\omega_i-\omega_0$ and $X_i=q_i^2-q_0^2$ for the three later lines. One exact relation $(\omega_i+h)^2=m^2+c^2q_i^2$ would require $D_i^2+2(\omega_0+h)D_i=c^2X_i$. The columns $X,D,D^2$ would then be dependent. The lowest line, the two line indices at the lower integer thirds of the band and the highest line give a strictly positive determinant from interval arithmetic in all four arms. The native intervals are [1.65444, 1.88319] on 18 dimers and [1.50402, 1.76277] on 20. The exact broad-band obstruction holds for any common additive offset in the measured clock units.

The route and contact laws come from the earlier physical experiments. The enlarged wave region, filter and width decisions were exposed before this local comparison, and the full spectra have now been read. They are records of defined finite simulations, with synthetic counts and source enclosures. A distinct later cohort can use the next untouched even prefix of the inherited route and the same time and spatial readers. Its law, enrolled region, uncertainty and comparator would have to be fixed publicly before it is opened. A claim of a limiting physical matter-wave equation also needs a common clock and ruler and corrections controlled in that scaling regime. The present certificate addresses the stated finite sizes. [Original route](../row_20_electric/PROTOCOL.md) · [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/c9b5707ac03285eb4c885115245ac2cd5e90273d/MODELS.md#L136)

## Read-only replay

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python -B -W error -m model.candidate_laws.interval_echo.openwave.row_30_native_wall.mobile_control
.venv/bin/python -B -W error -m model.candidate_laws.interval_echo.openwave.row_30_native_wall.mobile_control_audit
~~~

The first command reconstructs peak identities using the complete scout arrays and all output comparisons from the literal banks. The second requires only the standard library. To regenerate the author computation, pass the output flag and a fresh directory to the first command. The source digests, seed, denominators, all retained counts and the complete scouts are in the two archives. [Scout records](mobile_control_scout.npz)
