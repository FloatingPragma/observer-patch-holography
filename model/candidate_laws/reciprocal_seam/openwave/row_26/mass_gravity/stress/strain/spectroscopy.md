# Read the dimer’s phase against a separate local clock

The reservoir observer can distinguish the dimer’s **exchange strength** from a frequency change caused by unequal endpoint energies. Removing a single neighbouring load contact increases the observed frequency from 1 to $\sqrt{65}$ in the native clock unit. Changing which end loses the contact reverses the measured imbalance. Removing one from each end leaves the frequency at 1. The independently reconstructed exchange strength is compatible with 1 in all four settings. [Replay and reduction](spectroscopy.py) · [Counts, intervals and release pins](spectroscopy.json) · [Finite reconstruction](spectroscopy.lean)

## The two readings

At Level 2, use dimer owners 82 and 94. At Level 202, use 1597173372 and 1597173375. The second owner is the original vacancy reservoir. Its commissioned port-zero clock compares two oscillations of the native twelve-port cell with gaps $(5-\sqrt5)/2$ and $(5+\sqrt5)/2$. The clock’s two phase components are read at the beginning and end of the dimer hold on matched copies. Both hands constrain the same elapsed interval. Each counted appointment couples the clock and material readers to the same dwell of this apparatus. Transfer to a physical proper clock needs that event correspondence and a calibrated rate. [Port-zero calibration](../../../../row_03/local_clock_fringe/attachments.py) · [Stationary dimer preparation](../PARK.md)

Measuring a stationary parity level twice produces the same outcome at any gap. For spectroscopy, prepare a sharp left vacancy, use a quarter exchange in the intact station, and check the two stock orders in three bases before changing the contacts. The preparation has a quarter-cycle relative phase and contains both parity levels. At the end of the measured hold take separate copies for signed exchange parity $X$, the quadrature shifted by a quarter cycle $Y$, and the left-versus-right vacancy reading $Z$. The simulation samples all six initial and final probabilities and eight clock probabilities per arm. It checks that leaving the source exchange off produces a fixed fringe, that a balanced parity eigenstate stays fixed and that halving the coupling can mimic halving the dwell on the source while the independent clock distinguishes the two.

## Change a neighbouring contact at fixed dimer gain

The native dimer exchange stays live. Its two chosen spectators are single neutral uppers on all tagged births. Their exchanges were already held. Withdrawing an entire spectator contact now removes its **load** term too. The remaining local load and electric energies are retained. The replay constructs both columns of the full generator on the source subspace separately for every fine opening and both orders. Both Level 202 archive cuts agree on this microscopic comparison and use independently sampled count banks.

| Dimer | Left spectator contact | Right spectator contact |
| --- | --- | --- |
| 82–94 | 82–83 | 94–89 |
| 1597173372–1597173375 | 1597173372–1597173361 | 1597173375–1597173373 |

With the overall energy offset removed, the two-stock generator is $H=(\delta Z-JX)/2$. Here $\delta$ is the diagonal energy of a left vacancy minus the diagonal energy of a right vacancy, and $J$ is the exchange strength. A left withdrawal lowers the left diagonal by 8, a right withdrawal lowers the right diagonal by 8. Withdrawing both gives zero detuning. These changes use the ordinary load budget measured separately against the guard. [Guard and full-support ledger](source-work.json)

For an initial positive $Y$ reading and elapsed time $t$, let $\Omega=\sqrt{J^2+\delta^2}$. Then the expected signed readings are
$$
(X,Y,Z)=\left(-\frac{\delta}{\Omega}\sin(\Omega t),\;\cos(\Omega t),\;-\frac{J}{\Omega}\sin(\Omega t)\right).
$$
On a resolved first half-cycle, $s=\sqrt{X^2+Z^2}$ is positive. The observer obtains $\Omega=\operatorname{atan2}(s,Y)/t$, $J=-Z\Omega/s$ and $\delta=-X\Omega/s$. The reducer sees only the clock and stock counts and a stated frequency band $[0,10]$. It checks that the full elapsed-time interval keeps that band inside the first half-cycle. The signs of the detunings and the value of $J$ do not enter the reduction.

The table gives outward-rounded enclosures of the Level 202 radius-7904 intervals. Every binary count is a seeded binomial draw on $2^{24}$ prepared model copies. A single Hoeffding union bound gives at least 99% simultaneous coverage across the 168 count channels on the three panels under this independent-trial model. The reduction propagates the measured start-orientation error through the entire rotation, both clock uncertainties and the terminal quadratures.

| Withdrawn contacts | Frequency $\Omega$ | Exchange $J$ | Detuning $\delta$ |
| --- | ---: | ---: | ---: |
| None | 0.976–1.024 | 0.951–1.052 | −0.012 to +0.012 |
| Left | 7.963–8.153 | 0.940–1.059 | −8.189 to −7.807 |
| Right | 7.974–8.167 | 0.944–1.071 | +7.811 to +8.209 |
| Both | 0.975–1.023 | 0.951–1.050 | −0.011 to +0.012 |

The measured spectra calibrate this material probe under a real change of its enrolled support on commissioned copies. The settings identify neither an endpoint displacement nor an isotropic proper strain. The orbital energy offset and the support's traction can change while the gap remains constant. A proper strain derivative requires matched length and energy readings, including the exterior store and supports, through the same family. The contact labels above identify the exact interventions for comparison with any ruler. [Dimer ruler records](ruler.json)

Reproduce from the research checkout with the archived release mounted:

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m model.candidate_laws.reciprocal_seam.openwave.row_26.mass_gravity.stress.strain.spectroscopy
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_26/mass_gravity/stress/strain/spectroscopy.lean)
~~~
