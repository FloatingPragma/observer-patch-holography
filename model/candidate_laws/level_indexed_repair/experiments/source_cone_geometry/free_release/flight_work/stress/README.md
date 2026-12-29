# Does zero retained work mean zero support impulse?

On observer 3432’s return from receipt 1381 to 1382, three distinct stations each receive once and pay their caller straight back. At each station the mean cost of buying a job through its three doors returns to its starting value. If observers interpret those exchanges as reflections of a carrier with positive momentum, each station must recoil or transmit an impulse to a support. This offers a mechanical test at identified events on an already priced flight. [Underlying free flight](../README.md)

### 2a · Work at the turning stations

Use the original bounded Level 202 return, its equal-work guide control, and the guide change that shortens the return to two payments. For every immediate reversal, bid on independent copies immediately before arrival, after arrival and after the outgoing issue. The caller buys a signed job through a specified door. The ordinary flight receives no grants. The complete three-door mean at every turn is **2, 1, 2 grants**, while the price for the specific return door is **1, 0, 3**. Sending the job back restores the available work and advances the door.

| Acquisition | Turning observer | Payer and immediate payee | Receipt at turn | Outgoing issue |
|---|---:|---:|---:|---:|
| Original and matched control | 3617 | 3810 | 1262 | 1265 |
| Original and matched control | 4634 | 4421 | 925 | 928 |
| Original and matched control | 4216 | 4013 | 1103 | 1106 |
| Changed guide | 3621 | 3432 | 1294 | 1297 |

Each station listed is visited only once in the respective interval. The long flight also reverses at 3621 on its receipt 1293, but makes other visits there. We exclude that station from the three-station bound. The matched control reproduces the same three readings. [Bilateral bid books](books.json.gz)

### 2b · A signed reading a mechanical account must predict

Suppose an independent measurement identifies a reciprocal spatial link at each turn in a common inertial description. Let the outward direction point from the caller to the turning station, and let both legs lie within angle $\theta<\pi/2$ of the corresponding straight directions. If each incident and outgoing momentum magnitude is at least $p_*>0$, the sum of **local outward projections** of the three recoils plus momentum passed into their supports must be at least $6p_*\cos\theta$. Each incoming projection is at least $p_*\cos\theta$ and each outgoing projection is at most its negative. Distinct local directions enter the sum. The three force vectors could add to zero in the whole apparatus. The short flight gives the single-turn bound $2p_*\cos\theta$. The momentum standard and the mechanical readings remain to be supplied independently of the flights’ payment counts. [Checked projection and offset bounds](TurnBudget.lean)

For the whole closed path write $x_i$ for a fixed position assigned to the station at the $i$-th transfer and $p_i$ for the momentum on the outgoing segment. Centre the positions on 3432. Finite summation by parts gives the time-integrated moment

$$
 \sum_{\rm interior} x_i\cdot(p_{i-1}-p_i)
 = \sum_{\rm links}(x_{i+1}-x_i)\cdot p_i .
$$

The repeated endpoint contributes zero at this origin. Adding a common vector to every segment momentum cancels. For straight segments and positive longitudinal momenta the right-hand side is the sum of the length times momentum on each segment. Even with unit momentum throughout, the twenty additional transfers do not fix the size of that moment. In an example assigning varying distances to the inner stops the long/short ratio is $1+22\epsilon$ for every positive $\epsilon$. This example checks the spatial sum only. A work-only meter assigning one common vector to every payment gives zero for both closed walks. [Exact ledger and controls](read.py) · [Finite force balance](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StaticMassFlux.lean)

The static source-budget theorem needs independently calibrated rest work, uncovered energy, rim and bulk support work and a field residual on the same preparation. The signed reflection test concerns momentum during one passage; an interval-averaged stress also needs lengths, durations, the enclosing boundary and its supports. A fully equilibrated package could balance internal stresses. The flight and local bids do not establish that condition. An independent recoil and support measurement at the three registered tips, with an upper bound on each projected impulse and a lower bound on the incident momentum, would directly test the omitted term without measuring a gravitational pull. The energy-zero freedom $H\mapsto H+cN$ in number-based calibration remains separate from the cancelling common momentum offset. [Static source budget](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceWeighing.lean) · [Energy calibration](../../../../particle_identification/families/flags/small/source_energy/README.md)

The separate adaptive experiment at 3048 gives the same subsequent public readings when an original unit is replaced by a fresh unit at the same site and the same working preparation is restored. Any mechanical instrument built solely from those matched public readings inherits that equality. The three-tip comparison instead tests the predicted impulse on named turns of a tracked unit. [Adaptive replacement experiment](https://github.com/FloatingPragma/observer-patch-holography/tree/8bcf4edd66/model/candidate_laws/level_indexed_repair/experiments/particle_identification/families/face_returns/bounded_charge/unforced/returns/remote_probe/origin/adaptive)

Run `python3 -ISB read.py` for the new and original work bids and the mechanical alternatives. Run `python -IB acquire.py` in the reference-law environment for all new native copies and `lake env lean /path/to/TurnBudget.lean` from the RER Lean project for the finite inequalities.
