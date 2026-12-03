# What force makes the tagged stock keep up with a carriage?

A calibrated actuator and an independent carriage camera let observers operationally weigh the tagged weak stock on two commissioned Level 13 paths. The force needed for the same small acceleration nearly doubles after changing the stock's initial phase gradient. The energy measured against the same parked-colour reference changes only from about 16.08 to 16.52 exchange units. The weak-force calibration predicts the low-acceleration balance on both paths and fails at higher accelerations. This is an inertial response measurement, not a gravitational weight or a particle rest mass. [Complete counts](observer-weighing-suite.json) · [Replay](observer_weighing_suite.py)

## What each instrument records

Open the edge that would close each registered 18- and 30-port guide. Keep all the other guide path edges as booked. Use the native occupied–vacant load contrast and real swap on every retained edge. There is one mobile weak stock with its retained partner isolated. Both weak alternatives have the same orbital generator. Two launch preparations have the same sharp position probabilities. One has zero initial phase gradient and the other has gradient $\pi/3$. The initial position probability distribution is a localized packet, not a confirmed physical rest state in the bulk.

Apply equal and opposite phase pulses to the two coordinate registers of the stock and independent actuator. Pulse the stock every $1/8$ exchange-duration unit and let the reference pointer indicate the opposite integrated impulse on a separately calibrated free rail. Recover the drive force by dividing that pointer's measured recoil magnitude by the booked exposure. The actuator force is checked with true zero and independent signed force standards in the supplied meter. The coordinate assignment and coupling are controls from the [impulse meter](IMPULSE_SHELL_BENCH.md), not a claim that these coordinates or forces are observer bulk data.

After each clock interval, read the stock position on the supplied path ruler from a complete localization histogram on fresh copies. The compared accelerating carriage has its own marker and camera reads. Its drive is booked independently of the tag. Compute the signed acceleration response
\[
 a_{\rm odd}=\frac{\bar x(+F,t)-\bar x(-F,t)}{t^2}.
\]
The two sign arms have the same initial preparation. This contrast cancels common drift. It is an acceleration estimate from the displacement over a time window, not an assumption of uniform acceleration on the lattice. Each camera bank has 536,870,912 simulated starts with no selection on position. Separate phase banks read the excess energy under the undriven Hamiltonian before or after the applied pulse sequence. The colour-only idle reference has its own acquisition.

## Train a balance, then withhold the carriage readings

One small signed drive, nominal magnitude 0.06 over four clock units, determines the comparison coefficient $\mu=F/a_{\rm odd}$. Neither the reference calibration nor this fit uses the tag's energy. Reserve three force or duration combinations, and two independent carriage accelerations of magnitudes 0.05 and 0.19. Book new forces $\hat\mu a_{\rm carriage}$ before opening either of their camera records. The residual compares the tag with the measured carriage response at times 2 and 4. A balance requires the intervals to allow zero at both times, with a prespecified 0.00015 allowance in acceleration units. This is a test of the paired centroid records, not of a continuous stationary trajectory.

| Bench | Fitted force / acceleration | Drive to balance low carriage acceleration | First two lower-drive or shorter-duration predictions | High-drive prediction | Low / high carriage balances |
|---|---:|---:|---:|---:|---:|
| Declared continuum reference | 1.600 | 0.0800 | 2 / 2 | Pass | Pass / pass |
| 18-port, zero gradient | 1.098 | 0.0549 | 2 / 2 | Fail | Pass / fail |
| 18-port, gradient $\pi/3$ | 2.196 | 0.1098 | 2 / 2 | Fail | Pass / fail |
| 30-port, zero gradient | 1.097 | 0.0548 | 2 / 2 | Fail | Pass / fail |
| 30-port, gradient $\pi/3$ | 2.195 | 0.1097 | 2 / 2 | Fail | Pass / fail |

The continuum control assigns a test mass of 1.6 before generating the records. Its inferred simultaneous interval is 1.567–1.634 and both blind carriage comparisons pass. In the tagged-stock arms, at the held high force 0.28 and time 4, the low-force fit on the 30-port zero-gradient arm predicts an acceleration of 0.2553. The camera reads 0.2307. On the $\pi/3$ arm the held 0.19 carriage instead outruns the tag by about 0.0395 acceleration units at time 4. Neither is consistent with extrapolating the small-force balance within the count intervals.

In the symmetric drive comparison, the guide band gives a simple explanation of the phase dependence. Its group velocity is proportional to $\sin k$. An additional small force changes that velocity with a slope proportional to $\cos k$. A different phase gradient can therefore change the measured force-to-acceleration response without a different stock or a proportional change of its energy. This is a comparison of what observers weigh on that bench. No claim is made that the guide ruler and exchange clock define mechanical momentum in native v3, that the measured weight couples to gravity, or that $\mu$ is a Lorentz-invariant mass.

Replay from RER:

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B \
  -m model.candidate_laws.reciprocal_seam.particles.standard_model.observer_weighing_suite --verify
~~~
