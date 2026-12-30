# Does a clocked target carry its measured capture work while moving?

**One original grant saved one unit of work at each handoff and at its final resting place.** On the longest reflected flight, observer 2027 launched the target, received it back from 2004, and sent it to 2042. A separately funded pilot left 2027 before the target and returned after it. The same target visits the turnaround, reverses, and pays into the final vacancy. The grant remains in that vacancy after all other free activity clears. [Original clocked return](../equal_impulse/round_trip/README.md) · [Local bids](books.json.gz) · [Paired doors](doors.json.gz)

[Which payment came back?](hold/README.md) Changing when the driver pays can exchange the two funding histories while preserving both catcher prices and both later echo books. A detector at the other exit distinguishes the separated cases during the flight.

### Follow the numbered payments

On the complete Level 202 preparation, replay both the two- and three-contact outward routes from 2027, both receiving priorities, and four alternatives at the fork. They are a driver arriving there, one grant provided locally, a preset return door with no driver, and the unchanged fork with no driver. After release all science motion is free on the mounted guides. On each of the **16** exposures the archive’s bilateral ticket-order reader admits exactly one assignment of the target. The new run must match the entire original science book, including the independent clock and the grants that start the trial.

For each target handoff, compare copies immediately before and after the receiving station’s science credit. On each copy the receiver attempts **three consecutive jobs**, one per door. Each time it is unable to issue, give it a grant and retry. The receiver’s outgoing sequence and all three matching payee receipts must agree across the two purchases. All other services wait during an assay; the original flight proceeds without any purchases. At the fully settled target receiver repeat with zero, one or two extra local grants. These positive controls reduce the bid from **3** to **2** to **1** for the same jobs. Use their one-grant price difference as the unit and hold the in-flight bids out of that calibration.

| Three-contact outward route | Independently identified destination | Three-job bid just before / after the target arrives |
| --- | --- | --- |
| Driver hit, locally funded turn or preset return | 2004, 2011, 1994, 2011, 2004, 2027 | 3 / 2 at every visit |
| Final capture after that return | 2042 | 4 / 3 |
| Unchanged fork, no driver | 2004, 2011, 1994, then stationary capture at 2037 | 3 / 2 in flight, 4 / 3 at capture |

All **86** handoffs across the 16 exposures saved one grant. Each final catcher kept the deposit through complete clearance. The task price differed between a working station and an empty trap because a working station already held a resident. The one-grant *change* transferred between them. The test establishes a recoverable contribution attached to the travelling target at each recorded handoff, including the reflection and the stop. The unchanged fork sends the target elsewhere. The local grant reproduces the driver’s changed route. The positive load controls show the assay could resolve a larger contribution. [Independent reader](read.py) · [Native reproduction](acquire.py) · [Replay](replay.json)

### An upper bound on a proposed moving clock (OW-03 and OW-30)

On the reflected driver and local-grant arms with the original priority, the [independently commissioned work ruler](../equal_impulse/round_trip/ruler.py) assigns the squared outward chord $L^2=39/55$ for the short trip or $7/9$ for the long one, both before departure and after return. The reader verifies those earlier survey purchases on the **same** preparations. Outward and return both fall strictly inside the independently funded pilot’s two events at 2027. No conversion of the paid clock interval to seconds has been measured.

Suppose this chord is spatial distance in one stationary inertial frame, the elapsed lab time between the enclosing pilot events is $P$, and the same target is a timelike mode with limiting speed $c$. Let $T<P$ be the interval between its own departure and return. Its path has length at least $2L$. Concavity of $\sqrt{1-v^2/c^2}$ as a function of speed gives

$$
\tau\le T\sqrt{1-\left(\frac{2L}{cT}\right)^2}
  < P\sqrt{1-\left(\frac{2L}{cP}\right)^2},\qquad 2L<cP .
$$

This uses neither equal leg times nor a synchronized clock at the turnaround. If a material clock on this moving target advances in proper time with independently measured rest angular frequency $\Omega_0$, the magnitude of its **unwrapped** phase advance must be less than $\Omega_0 P\sqrt{1-4L^2/(cP)^2}$. The correction under the square root therefore has numerator **156/55** on the short route and **28/9** on the long route, in squared work-ruler units. These conditional test values follow from the measured geometry and enclosure. A single phase reported modulo a whole turn could alias this difference.

The same range and clock fact implies that some part of the excursion has speed above $2L/P$. A model in which the observed one-grant saving is the *entire* energy throughout motion and at rest would then assign the same energy to that part and to rest, while a positive rest mass on the relativistic energy–momentum relation would require greater energy there. Our instrument resolves the scalar at the individual handoffs. It does not measure intermediate kinetic energy, momentum, or transported phase. In particular, interpolation with changing kinetic energy between handoffs is still possible. The separate 511 keV anchored capture and the gravity team’s independently priced loads have their own preparations. No transfer of their inertial mass, proper-time scale or electric calibration to this target was assumed.

The missing comparison is an independent phase measurement of the **same released and stopped target**, with the unit $cP$ in the work ruler and a rest beat per pilot interval. Moving only the clock or fitting its tick rate to these flights would leave a detector rhythm and a body-carried rhythm indistinguishable. A measured optical or matter dispersion does not follow from the constant cargo price.

Run `python3 -IBS read.py` to audit the original target assignments, all bids, the local closing events, the two ruler panels and the replay. In the candidate scientific environment, `python3 -IB acquire.py` reacquires the science and all local price comparisons.
