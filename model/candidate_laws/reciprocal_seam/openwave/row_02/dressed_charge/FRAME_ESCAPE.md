# Which charged line stays localized with the exit open?

**One line has zero probability at the exit for all times.** At unit exchange gain its energy is $1/4$ above the all-parked apparatus. A sharp launch at the entrance has weight $1/5$ on this line. All five lower lines reach the exit. The other four lines do too. This is a prediction for each of the [thirty supplied arms](FRAME_ARMS.md) on replicas. The survival test needs no phase or frequency selection.

[Open release and detector](frame_escape.py) · [Independent checks](test_frame_escape.py) · [Stationary recurrence in Lean](ChargedBand.lean) · [Sharp scale](FRAME_SHARP.md) · [Shaped scale](FRAME_SCALE.md)

## What is opened?

Use Level 4 of `20261203-electric-seams-v1`, seed 2026120113. Run manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The first strict pair is 10–11. The first path is 10, 11, 8, 260, 304, 307, 305, 316, 310. Observer 9 reads the side exit from 11. The next entrance and exit are 154 and 179. The replay lists all thirty. Use observer 10's continuing comparisons at one matched c4 step each, exchange exposure $1/3$ per comparison. Use the simultaneous generator and the measured neutral unit of exchange. All timing, gates and coherent controls after preparation are supplied. No original archive event is a measurement of this opening.

Start with all thirty negative stocks stored. Exchange the upper on each proposed exit with a vacant connector, taking the first thirty in numerical order outside the mobile paths and reserving 3010 for the [optional neutral register](FRAME_NEUTRAL.md). Use endpoint transpositions along the tree. These preparations restore every electric reading before activation. Enable the eight path contacts and the new contact from position 1 to the exit, all with the same gain $J$. Keep every other material contact parked. There is no circulating field mode on the tree.

A sharp transfer from storage to position 0 gives the original aligned entrance stock. The initial local charge assignment, transport of the upper, preparation of the supports and alignment are as in the [loaded arms](FRAME_ARMS.md). Both collars and both locations are retained under the sharp correction. A launch at position 1 without alignment gives zero overlap. The original observation of a strict pair alone does not prepare a confined line.

## Unmonitored release

Write $D$ for the oriented incidence matrix of the ten positions, with exit last. Observers measuring changes in squared electric readings from the parked blank obtain
$$
36H=\operatorname{diag}(-9,-30,-27,-30,-27,-30,-27,-30,-9,-45)+18J D^\mathsf{T}D .
$$
For example the new outgoing reading at 11 starts at $-4$ thirds. Moving the lower to 9 adds three thirds, a change of $-15$ in the squared reading. The program measures each total by transport and independently by charge balance on every cut.

A stationary line with zero exit amplitude also vanishes at position 1 by the exit equation. If the entrance vanishes too, the entire word is zero by recurrence. Thus the entrance fixes $W=J/2-1/4$. At $J=1$ the unique unit word is
$$
r=(1,0,-1,0,1,0,-1,0,1,0)/\sqrt5.
$$
This eigenvector remains confined for every exposure even if no one checks the exit. In a finite spectrum, an amplitude vanishing for all times has zero contribution at each distinct frequency, by differentiating at zero. Thus every permanently confined input lies on this line. Independently, the matrix with rows $\langle9|(36H)^k$ for $0\le k<10$ in position numbering has rank nine. The tests count five eigenvalues below $1/4$ and four above by exact real-root counts on the remaining polynomial. Closing the exit instead confines all nine mobile modes.

## How long must the detector wait?

Measure the occupancy of the exit alone every six comparisons. Stop on the first click and retain the time of failure. On a sharp entrance the probability of no click after 8,192 inspections lies between $1/5$ and $1/5+10^{-36}$. The unwanted component has probability below $10^{-36}$ before normalizing the retained sample. Two independently prepared entrances give the product of the survival probabilities. The current across each arm's outer boundary is zero, so the two generators add on these sectors. Superpositions across different arms survive coherently if the no-click records and controller records agree.

For the bound let $Q$ remove the exit and the confined line, and put $K=Q\exp(-2iH)Q$. The line evolves separately. The replay certifies $\|K^{8192}\|<10^{-18}$. It also doubles every exchange gain without changing the routing or clocks. There the exit observability matrix has full rank. With only the exit removed the corresponding norm is below $10^{-12}$, so even the best input on the nine sites survives with probability below $10^{-24}$.

To reproduce the bound, realify the ten-dimensional action. The skew generator has norm at most 11 from the absolute row sums. Its degree-96 Taylor remainder is bounded by $11^{97}/97!$ by the unitary integral remainder. Evaluate this polynomial and both projections exactly, then round the matrix in units of $2^{-100}$. The initial operator error in these units is at most 21, including the Frobenius bound on all rounded entries. At each of thirteen squarings bound the next error by $3e+20$. This uses the contraction of the exact matrix and the checked condition $e<2^{100}$. Compare the final integer Frobenius norm plus the error allowance with the stated bound. A floating-point replay separately sums all the click probabilities.

## Which alternatives also stay confined?

Set $t=1/J$ and fix $x_0=1$, $x_1=0$, $x_2=-1$. Through the interior, $x_{i+1}=a_i x_i-x_{i-1}$, with $a_i=1-t$ at even positions and $1-7t/6$ at odd positions. The far endpoint demands
$$
x_7=t(t-1)(7t-13)(7t^2-13t-12)/36=0 .
$$
These are the only finite positive gains with a confined line.

| Gain | Energy above storage | Sharp entrance weight |
|---|---:|---:|
| $1$ | $1/4$ | $1/5$ |
| $7/13$ | $1/52$ | $49/268$ |
| $(\sqrt{505}-13)/24$ | $(\sqrt{505}-25)/48$ | $(645+\sqrt{505})/8480$ |

A held reading at position 3, owner 260 on the first arm, separates the three without fitting their energies. Its amplitude relative to the entrance is $t-1$. Only the unit-gain charged line vanishes there. An extra inspection at 260 on a fresh retained copy tests this zero.

For a neutral control keep the lower in its store and trade the upper one step farther out for the entrance vacancy. The same contacts now give zero electric cost everywhere. The confined word is $(1,0,-1,-1,0,1,1,0,-1,0)/\sqrt6$ at $J/2$, with entrance weight $1/6$ **for every positive gain**. Thus confinement alone fixes neither electric sign nor a positive charging cost. Even at unit gain the negative line lies above a specific charged store. Its energy difference from the neutral line equals the electric work of returning the lower to the entrance. A separate [impulse experiment](FRAME_INERTIA.md) closes the side contact and resolves a different frequency on the same nine sites.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -O -W error -m "$pkg.frame_escape"
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_frame_escape.py
~~~
