# Charged flight on the neutral partner's clock

On a fresh Level 202 replica, the sign of a sharp charge's displacement reverses when the order of the same five exchanges reverses. Observer 1557806150 records the same five changes on its neutral material clock in both runs. The active charged bonds each receive one complete exchange and do zero electric work. These clock and flight records distinguish the order of transport. They leave the continuous exchange rate relative to the neutral hand ambiguous. [Collider records](flight.json)

## Preparation and reads

The birth booking of `20261203-electric-seams-v1/level202-r7904` has owners 1557806150 and 1557806151, rank address 49 and manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The balanced-field preparation is supplied on a replica of the enrolled face. The replay executes each of the four signed repair branches. With its herald retained, every branch brings the negative lower to 1557806148 and the neutral upper to 1557806150. The field, compensating charges and charged guide agree across the four branches. [Source preparation](../free_scale/README.md) · [Native operations](flight.mjs)

The six charged receivers are, in path order, 1557806168, 1557806192, 1557806148, 1557806856, 1557806904 and 1557806884. Each receiver measures the terminal load and compares its complete outward cut against the peers' reversed fluxes. The hit has one load and charge −3 in thirds of the elementary charge. The remaining five receivers record vacancy and zero enclosed charge. Face advances and other contacts are parked.

On the disjoint enrolled bond 1557806150–1557806857, the neutral partner starts at the first owner. Following each charged booking, the controller books one full exchange on this clock bond. The first owner records its own load after every exchange, including the initial reading. The second owner has the complementary load and both cuts enclose zero charge. One hand change defines one tick of this driven instrument. This compares endpoint records at equal hand counts. Conversion of a tick into a duration of autonomous propagation requires a separate calibration.

| Five charged services | Clock at 1557806150 | Receiver with one load and charge −3 |
| --- | --- | --- |
| Leftmost bond first, then rightward | 1,0,1,0,1,0 | 1557806192 |
| Rightmost bond first, then leftward | 1,0,1,0,1,0 | 1557806856 |
| Withhold charged services, clock enabled | 1,0,1,0,1,0 | 1557806148 |
| Leftmost first, withhold clock services | 1,1,1,1,1,1 | 1557806192 |

Across all 120 orders the six endpoint counts are **40, 20, 0, 20, 25, 15**. Each count enumerates deliberate settings with a sharp result. An independent count follows by ranking the bonds. To get at least \(k\) steps in a given direction, the first \(k\) bonds in that direction must occur in increasing order, with the opposite first bond anywhere after the first one. This occurs in \(k/(k+1)!\) of all orders, for \(k\) up to the number of available steps. A crossed bond has spent its service, so the charge cannot reverse. The test checks this count and the endpoint of every individual order. [Independent enumeration](test_flight.py)

## Does a reversed electric slope change the flight?

Before starting the clock, the owners send the same negative stock once round the six-owner face and return it to its original address. Reversing the circuit on a fresh copy reverses its electric winding. To calibrate each field, on separate copies the launch owner sends the charge one pitch left or right and compares the reciprocal readings on that bond. After the positive circuit, a rightward transfer changes the outward flux from +3/2 to +9/2. With the opposite circuit the change is from −9/2 to −3/2. In the guide's c4 energy units the two rightward work readings, \((F_{\rm after}^2-F_{\rm before}^2)/36\), are **+1/2 and −1/2**. The leftward calibration gives the opposite signs. The balanced rightward transfer changes −3/2 to +3/2 and costs zero. [Calibration copies and terminal work](flight.json)

For each of the 120 service orders, the neutral clock and the terminal lower address agree at all three slopes. An order ending \(d\) pitches from the source accumulates electric work \(+d/2\), zero or \(-d/2\) according to its winding. The material displacement response to reversing the calibrated slope is exactly zero on each order. The complete exchange fixes its output labels for each sharp input, and the field records its transported charge. This externally driven schedule therefore gives no estimate of a free inertial mass from displacement divided by force. A continuous release with simultaneous electric phase and exchange is a different physical intervention. [Continuous-force comparison](../../field_impulse/README.md)

## Which continuous rates agree with these clocks?

Let \(S_e\) be the complete dressed exchange on one guide bond. Two crossings restore the entire material and electric word, and a vacancy-vacancy service is the identity. Thus \(P_e=(I-S_e)/2\) is the odd projector on the six-word guide. For a service of unit duration in a proposed interpolation, take \(H_e^{(g)}=g\pi P_e\) in units with \(\hbar_*=1\). For every positive odd integer \(g\),

\[
e^{-iH_e^{(g)}}=I-2P_e=S_e.
\]

Keep the neutral hand fixed at \(g=1\). Products of complete charged services on any ordered bonds are the same operators for all odd charged gains. The equality survives input superpositions, terminal charge and phase measurements, and reads between whole services. With the continuous simultaneous five-bond interpolation of the balanced guide, the curvature inertia in neutral units scales as \(1/g\). In particular, gain 1 and gain 3 give inertias 1 and 1/3 and identical records on this menu. The experiment supplies neither a simultaneous continuous release nor an absolute rest-energy comparison. [Continuous dispersion calculation and units](../free_scale/README.md)

For these two gains a calibrated one-third contact on a sharp charged-vacancy bond would give transfer probabilities \(\sin^2(\pi/6)=1/4\) and \(\sin^2(\pi/2)=1\). These are predictions for an independently calibrated fractional contact. A controller that supplies its own rotation angle fixes the corresponding comparison by construction. Even exact readings on a grid of fractions with denominator \(d\) leave \(g\) and \(g+2d\) tied, because the two odd-mode phases then differ by integer multiples of \(2\pi\). A proved gain range or an additional clock/exposure protocol can change that identifiability. The printed law's kinetic coefficient and the physical rest mass enter through distinct premises. [Continuous timer and its scope](../free_scale/README.md)

From the OPH root, use Collider commit `137ed066329209f82bab318f26ec8f11eb942359`. The replay checks the binary, field reader, manifest, wiring and input word digests. The terminal and clock panels come from complete native comparisons on these prepared replicas.

```sh
node model/candidate_laws/reciprocal_seam/openwave/row_02/electron_weighing/dispersion_scale/flight.mjs --collider PATH_TO_COLLIDER --verify
python -m unittest discover -s model/candidate_laws/reciprocal_seam/openwave/row_02/electron_weighing/dispersion_scale
```
