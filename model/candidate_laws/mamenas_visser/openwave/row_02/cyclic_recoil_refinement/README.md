# Held optical recoil through a finer native period

On both My Passport releases, the same two optical impulses recover the same finite standing line on the coarse and staggered countershifts. The refined free clock advances faster at both nonzero momenta, as predicted by the finite two-half-period identity. The measured squared-shell discrepancy shrinks at both momenta. A boundary-only control read on the same half-period timetable reproduces the coarse clock. [Design](DESIGN.md) · [Detector records](records.json.gz) · [Independent decoder](verify.py)

The two preparations are level 12, cell 4194413, port 0 and level 13, cell 16777454, port 9. Both simulations retain the same marked triplet, coherent rails, archived clear witness, 46 gateway histories and ten physical port labels of each prior countershift. The optical loop is the original 5,120-rod loop. The shared probe gives a half-to-full clock phase ratio in **[0.499956, 0.500041]**. Timed half-rod pulse stops and zero-coin charge tests identify the actual native arrival port at both strokes, including wrap. The folded grating operates at the restored aperture and the recorded photon winding differences give $p=\pm2\pi/5$ and $\pm4\pi/5$ in both programs. [Prior optical winding ledger](../cyclic_optical_recoil/README.md) · [Half-step and rod acquisition](measure.py)

Each native half step uses one of the actual prior matchings. After the first one the paired ports are $(B_j,A_{j+1})$, midway between the original pairs on the supplied optical chart. The matching returns the alternating clear standards to the right order for that shifted coin. The fine program uses quarter-angle coins around each of the two half steps, so the middle pair receives an additional coin before the ports return to the original aperture. The separately counted standing half clock agrees with half of the full-period standing phase. The refined program still compares the five original full-period winding indices. [Full port and coin check](refined.py)

| Held impulse magnitude | Increase in free material phase per common period | Coarse $g^2+p^2-E^2$ | Refined $g^2+p^2-E^2$ |
| --- | --- | --- | --- |
| $2\pi/5$ | [0.01962, 0.02071] | [0.06626, 0.06805] | [0.01442, 0.01625] |
| $4\pi/5$ | [0.08202, 0.08324] | [0.47510, 0.47897] | [0.06521, 0.06859] |

These simultaneous 99% bounds contain every donor, station, launch and illumination direction. The optical losses alone resolve the same increase at each impulse after including both finite pulse-detuning allowances. The optical-only finite inversions at both resolutions agree with the independent common rest-phase interval, **[0.33612, 0.33648]** at level 12 and **[0.33609, 0.33649]** at level 13. Photon and material clocks, the half-stop controls and the pulse timing use separate count banks. [Count reconstruction](verify.py)

## Finite consequence on the measured schedule

Let $g$ be the common standing phase and $p$ the measured phase per old rod in the common units. The coarse program has $\cos E_C=\cos g\cos p$. Each fine step has half the rod and period and acts on the separately aligned clear references at its actual paired ports. Its full return has $\cos(E_F/2)=\cos(g/2)\cos(p/2)$. The finite identity gives

\[
\cos E_C-\cos E_F=\tfrac12(1-\cos g)(1-\cos p).
\]

The same principal rest phase follows at zero impulse. At either nonzero impulse on this branch, the identity makes the full-period refined phase larger. The recorded values also give the decrease in the squared-shell discrepancy shown above. The half-time readings with the original boundary coin reproduce the coarse phase. This distinguishes the extra physical coin on the shifted pairs from simply adding intermediate observations. [Checked finite implication](Refinement.lean)

The measured result establishes the finite refinement relation and the common standing line on this prepared, source-matched schedule. The optical impulse and free clock have the same ruler and time standards within this apparatus. The next comparison must test whether the same line and calibration transfer to a separately assembled native cycle. **OW-02 remains Partial.** [Mass-shell premise](../charged_recoil/ChargedRecoil.lean)

Replay from the research repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.cyclic_recoil_refinement.measure
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.cyclic_recoil_refinement.verify
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/cyclic_recoil_refinement/Refinement.lean)
~~~
