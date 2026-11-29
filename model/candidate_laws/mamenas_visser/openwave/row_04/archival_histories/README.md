# Locating a released polarization after two independent histories

In the Mamenas–Visser 12-port cell, observers who compare two copies after **different** sequences of bookings often miss the source with the original high-SWAP detector. After 150 bookings it resolves the launch port on 12 of 60 archived orientation pairs. If each observer adjusts the terminal detector for the turns recorded in their own history, the computed sign probabilities identify the launch port on all 60. At the same exposure, both the quarter-exchange and the erasure controls leave all 60 unresolved. [Full port probabilities](results.json) · [Independent reconstruction](reconstruct.py)

## What the observers compare

One port receives a pure first-triplet donor prepared along the two launch ports’ summed directions. The other eleven receive the tracial mixture of the same triplet. Each booking posts the oriented seam and three comparison signs from fresh endpoint stocks. Each receiver can keep the subsequence touching its own port. A cell observer counts completed bookings. At the terminal appointment, the two receivers bring their separately prepared local registers together for a SWAP sign. The original study used the same booking history on the two preparations of each sign bank. Here the first copy takes the archived lab A history and the second takes the archived lab B history for the same launch orientation. The matching uses the recorded preparation label to define the cohort. Both detectors scan all twelve ports before comparison with the launch address. [Archived protocol](../independent_release/DESIGN.md) · [Archived records](../independent_release/records.json)

At each port let $U_A,U_B$ be the ordered rotations from its two posted histories. The historical instrument has conditional plus probability $(1+\operatorname{tr}(\rho_A\rho_B))/2$. The new instrument implements the calibrated inverse rotations at the **terminal detector**. This requires a known local axis frame, the candidate’s turn calibration, both local tapes and independently reproducible preparations. Each inverse is fixed by the port’s own tape, including its signs. The evaluator uses the preparation and evolution to predict the sign law. The detector setting and address rule use only posted records and these calibrations.

On the occupied triplet the asserted product endpoint service gives $\rho_j=U_j\rho_0U_j^\dagger$ at each port on every finite tape. The history-adjusted plus probability is therefore

$$
p_+=\frac{1+\operatorname{tr}[(U_A^\dagger \rho_A U_A)(U_B^\dagger \rho_B U_B)]}{2}
    =\frac{1+\operatorname{tr}(\rho_0^2)}2 .
$$

It equals one at the polarized port and two thirds at each host. This identity permits unrelated schedules and contrast signs on the two prepared copies. With the original detector the home probability depends on the squared overlap of two differently turned axes. A low reading can therefore come from a persistent polarization. The historical release calibrated the product service and sampled its original detector. [Release method and calibration](../../release/row_04/METHOD_NOTE.md)

The history-adjusted detector has an exact model prediction and an archival calculation. A physical test would need a launch comparison between the two independently prepared stocks and a calibration of the relative return frames. For the identical real pure donor used here, a relative residual rotation of angle $0\le\beta\le\pi/2$ gives squared overlap at least $\cos^2\!\beta$. The high-port probability still exceeds $5/6$ for every donor axis when $\beta<\arccos\sqrt{2/3}$, about 35.26 degrees. Unitary errors leave the tracial hosts invariant. This bound concerns frame error alone.

## Results on the archived bookings

The entries count orientation pairs whose **conditional Born probabilities** put one port above $5/6$, all eleven others below $5/6$, and the high port at the launch. A numerical margin of $10^{-10}$ exceeds the probability rounding in the saved record. All remaining pairs give an unresolved address. Each port’s minus probability is one minus its saved plus probability. The two cross-history meters yield calculated probabilities. The sampled signs in the archive belong to the original matched-history banks. [Complete reconstruction](results.json)

| Completed bookings per copy | Native, original detector | Native, history-adjusted detector | Quarter exchange, adjusted | Erasure, adjusted |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 60/60 | 60/60 | 60/60 | 60/60 |
| 1 | 54/60 | 60/60 | 60/60 | 42/60 |
| 11 | 27/60 | 60/60 | 18/60 | 2/60 |
| 37 | 11/60 | 60/60 | 0/60 | 0/60 |
| 150 | 12/60 | 60/60 | 0/60 | 0/60 |

At 150 bookings the original native home probability ranged from 0.5000356505 to 0.9950160844. Under the quarter-exchange control, the history-adjusted home probability ranged from 0.6666443030 to 0.6667613161. Erasure gave two thirds at every port. Both changed laws received the native tapes to hold the appointments and posted signs fixed. A deterministic full exchange at each booking is another control. It left a sharp mark somewhere in every archived release, at home in 3/60 histories of lab A and 5/60 histories of lab B at 150. These last figures are calculated positions of the moving mark. [Source and control equations](reconstruct.py)

As a check on the reconstruction, the historical terminal **draws on matched tapes** resolved all 60 launch orientations in each simulated lab at 0, 1, 11, 37 and 150. At 37 and 150, matched-tape exchange and erasure drew no resolvable addresses in either lab. The largest deviation between our conditional predictions and any archived SWAP-plus rate was 0.006918 rounded up. For the separate fixed-axis detector it was 0.006424 rounded up. Both are inside the original simultaneous 99% sampling radius of 0.011067 rounded up. This radius applies to the original terminal banks. The 60 cross-history pairs are an exploratory reuse of their tapes. [Historical observers and counting allocation](../independent_release/README.md)

The physical claim concerns one freely released polarization. The experiment supplies the preparer, the observer frames and stationary product endpoint service. Attribution of the original endpoint choice and an electron identification remain open. The release audit holds the full-credit request under A6 and historical D3/G1. The separately proposed future history comparison uses its own seeds and detector. This reconstruction reads only the two historical seeds 640411 and 640412. [Independent release audit](../../release/row_04/INDEPENDENT_REVIEW.md) · [Prospective design](../../release/row_04/PREREG.json)

## Reproduce

Run from the RER root with Python, NumPy and SciPy. The checked environment used Python 3.12.6, NumPy 2.3.5 and SciPy 1.18.1.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B -W error model/candidate_laws/mamenas_visser/openwave/row_04/archival_histories/reconstruct.py --check
```

The script verifies the archived receipt’s SHA-256, rebuilds the labelled icosahedron from graph distances, constructs the triplet rotations from the generator equations and propagates each of the 120 complete posted tapes. It imports NumPy, SciPy and Python’s standard library. The reconstruction and its input contain no new random streams. The full result contains 12 probabilities for each arm, meter, stop and orientation, given in units of $10^{-10}$. The terminal address comparisons use the unrounded probabilities. An explicit `--output NEW_PATH` writes a deterministic copy and requires a fresh file.
