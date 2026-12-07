# Reverse two holds and read the source on the same clocks

Two observers start with the same stationary dimer preparation. They record its exchange parity, change the left and right material contacts in succession, and read on which side the vacancy appears. Reversing the two holds changes the correlation between the initial parity and the final location from **+0.477091 to −0.477091**. Each endpoint has a vacancy in half the preparations in both orders. The change appears when the observers compare their two records. Both orders give the same calibrated electric echo and agree on elapsed time using three separate material clock readings. [Native counts and returned marks](readings.json)

## The source and the records

The dimer owners are 82 and 94 on Level 2 and 1597173372 and 1597173375 on both Level 202 cuts. Start with the stationary even or odd one-vacancy state prepared by the original parity measurement. Keep both outcomes and write $p=+1$ or $-1$. For one dwell withhold the left spectator load, then switch to withholding the right load for the second dwell. Restore the nominal setting at readout. Repeat on fresh copies in the opposite order. In each arm both spectators' exchanges remain parked and the central dimer exchange stays live. Either endpoint can supply the final record $Z$: +1 for a vacancy on the left and −1 for one on the right. [Stationary preparation](../../stress/PARK.md) · [Spectroscopy of the two separate contacts](../../stress/strain/spectroscopy.md)

Subtracting an unobservable scalar from the full native material generator gives $H=(\delta Z-X)/2$ for every tested branch. The left withdrawal has $\delta=-8$, the right withdrawal $\delta=+8$, and the intact and symmetric settings have $\delta=0$. Changing the contact adds a signed endpoint energy difference while the exchange coefficient stays one. The full generator replay checks closure on the dimer sector. The neutral vacancy and upper single have equal charge, so exchanging their order leaves the electric pointer fixed. Different initial fine-stock and pointer records can contribute different scalar phases; each traced branch gives the same tagged-location probabilities. [Generator and counted experiment](measure.py)

A pure change of the elapsed parameter acting on the intact exchange generator preserves a recorded even or odd parity for every duration. A preserved parity has equal left and right probabilities, including in the presence of an arbitrary scalar phase. It predicts $\langle pZ\rangle=0$. More generally, a scalar acting on a *single* fixed-clock generator cannot change the result just by exchanging two time-independent dwell settings: the two evolutions commute. For the native opposite contact settings a dwell $\pi/\sqrt{65}$ on each side gives two exact half-turns about different axes. Starting in the even state yields $\langle Z\rangle=2016/4225$ or $-2016/4225$ according to their order. Starting in odd parity reverses the position signs and preserves the same $pZ$ result. [Lean parity null and rational half-turn proof](Order.lean)

## Clock and echo comparisons

The primary trial uses **$\pi/8$ per dwell**, selected independently of the source’s tilted frequency. The reservoir owner reads the two native port-zero transitions with gaps $(5-\sqrt5)/2$ and $(5+\sqrt5)/2$. A separate held exchange clock at 315–312 or 1597173339–1597173337 supplies the unit-gap phase. The outlets of this reference pair are parked and its surrounding load costs match by construction. All three readers compare measured cosine and sine quadratures at the opening, switch, and finish. Their elapsed-time intervals overlap for every order. These are commissioned local comparisons on matched copies. [Clock calibration and holding contacts](../../stress/strain/ruler.md)

Each sender also issues a marked winding on its private electric aperture. The far endpoint recognizes its arrival by its own two-sample flux phase and issues the return. The sender checks the answer against the same outgoing field without the reply. Swapping the order of the two material loads leaves the raw front amplitudes, both local phase pairs and the turnaround-corrected range identical. The baseline range is one sender landmark unit in each direction. A separate extra-wait control raises the raw reading to 1½, with corrected reading one. This protocol binds one measured material dwell to one commissioned native field advance; it does not derive their common physical time unit. The charged writing circuits are extended, and their setup time is outside the flight measurement. [Electric pulse and delay calibration](../../stress/strain/ranging.md)

The independent material hands also bound the scale of the *same* prompt light return in their own unit. For each order, add their two common dwell intervals and halve the sum. On Level 2 the resulting radar intervals are [0.388815, 0.396728] and [0.388404, 0.396986]. Dividing the left-first range by the right-first range gives [0.979419, 1.021428]. The corresponding bounds are [0.978319, 1.024017] and [0.979101, 1.022895] on the two Level 202 cuts. All admit unity while the tagged source correlations have opposite signs. A single constant material-to-electric calibration multiplies both ranges and cancels in each ratio. [Clock intervals for the two legs and both orders](readings.json)

| Simulated joint 99% bounds on $\langle pZ\rangle$ | Left then right | Right then left |
| --- | --- | --- |
| Level 2 | [0.46683, 0.49338] | [−0.49042, −0.46387] |
| Level 202, cut 3000 | [0.46645, 0.49299] | [−0.49203, −0.46549] |
| Level 202, cut 7904 | [0.46189, 0.48843] | [−0.48919, −0.46265] |

The count banks contain $2^{17}$ sampled parity–position pairs per order and $2^{23}$ simulated copies per binary clock read. A union bound spans all three panels, all orders and all reported clock components. The tilted half-turn prediction also survives timing uncertainty: either unitary leg changes any normalized expectation by at most $\sqrt{65}$ times its timing error. Using both clock boxes leaves a signed contrast greater than 0.29 in every crossed order. The intact/symmetric order controls retain zero expected correlation. Omitting the logged initial parity leaves equal terminal populations in every case.

The parity–position record identifies a local material response that pure clock retiming cannot produce. A universal gravitational clock change could coexist with this response, and all local clocks could share it. Inferring that change requires a comparison to an exterior observer or a same-law theorem fixing the exterior clock from independently measured source records. Static source identity and stress, physical proper time and a common metric for free matter and light remain separate premises.

From the research checkout with the pinned release mounted, run

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.mass_gravity.common_geometry.clock.measure
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_26/mass_gravity/common_geometry/clock/Order.lean)
~~~
