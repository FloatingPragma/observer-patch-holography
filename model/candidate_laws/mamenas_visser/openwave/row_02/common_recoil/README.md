# A common clock and signed recoil meter on the formed charged stocks

Both simulated stations resolved opposite cyclic impulses and a zero impulse on the **same 18 naturally deposited charged donors**. Direct position imaging and a separate path-phase meter found stationary phase under both the ordinary delivered service and the retained-contact release. A coherent comparison on the same material moved the charge pattern in opposite directions. The experiment calibrates a common cyclic recoil comparison without a target lepton mass. A calibrated linear impulse and a rest-to-moving energy reading on this stock remain open. [Complete recorded launches](records.json.gz) · [Replay summary](results.json)

| Shared comparison | Recorded result across the two stations |
|---|---:|
| Admitted joint impulse trials on the formed donors | 241,600,424 |
| Material recoil −1, 0, +1 in cyclic Fourier bins | 38,655,400 / 86,976,773 / 38,665,423 |
| Correct one-edge challenge echoes | 46,061 of 46,080 |
| Independent Ramsey clock rate in radians per posted offer | [0.49585, 0.50467] |
| Upper bound on native impulse-conditioned spatial phase, both readers | 0.11354 rad |
| Upper bound on the corresponding native displacement | 0.04518 ring edges |
| Lower bound on either opposed displacement in the coherent control at tick 3 | 1.06814 ring edges |
| Largest point-estimate difference between the two held detector readings | 0.00788 ring edges |

## Independent calibration

The two archived 4,096-address windows contributed nine original one-mark donors apiece. Each source record identifies its level, cell, donor port, five actual ring ports and the digest of the five reconstructed archived stock vectors. Copies of the original localized stock enter a separate no-aperture arm. The main arm retains the calibrated coherent preparation of the cyclic Fourier bins $(-1,+1)$ on translations of those very stocks. A supplied probe begins in its zero bin and sees a phase of $\pi$ when it shares the marked site. Measuring the probe in its Fourier basis records $r$. The indicated material kick is $-r$ modulo five. On independent calibration copies, the material and probe momentum readers keep both values and their original-start denominator. Every admitted pair sums back to the incident bins. A separate pure zero-bin standard resolves the sign of each kick directly, and cutting the coincidence pulse gives only zero. The two other recoil bins and every refused aperture are kept. [Protocol](DESIGN.md) · [Original recoil apparatus](../charged_recoil/README.md)

Each observer sends keyed round trips both ways across every actual ring seam on reference stocks. Every accepted reply occupies two clock opportunities, setting one edge as one half return. All 19 uncut nonreturns and all cut erasures are recorded. There are zero wrong accepted keys. The private challenge and its answer have their own fresh banks. The independent 0.5-radian optical Ramsey reference is measured at each held stop on fresh copies. These comparisons fix the station's offer and ring units without a reference lepton mass. The conversion from ring winding to physical linear momentum and the relation between this clock and a material free-energy standard require additional calibration. [Two-rail relay](../../row_21/radar_frames/README.md) · [Finite mass-shell hypotheses](../../../../../../Lean/Geometry/MassShellKinematics.lean)

## Held displacement and phase

One observer images the final marked location by the five-sector census. From those counts they form the spatial harmonic $\mathbb E[e^{4\pi i j/5}]$. A separate observer couples a path probe to the marked site and reads both quadratures of the harmonic directly, after commissioning the five phase settings on separately prepared known placements. The two readers use disjoint terminal cohorts with the same aperture, impulse and source definition. Each reader uses 16,777,216 original starts per arm and hold time, or per arm, hold time and quadrature. All angular shifts refer to the principal phase of a spatial density grating. A measured phase $\theta$ means a shift of $5\theta/(4\pi)$ ring edges modulo the grating period. The coherent reference displacements at the three held stops all lie within this branch. [Acquisition and reconstruction](__main__.py)

The retained-contact identity averages the occupied endpoints on its booked seam for any recorded orbital. On the ring the marked location holds with probability $4/5$ and moves one edge in either direction with probability $1/10$ per offer. A cyclic impulse multiplies each location amplitude by a phase while preserving the initial location density. The native map then preserves this equality of densities at every stop. Its harmonic-two contrast falls by $4/5+\cos(4\pi/5)/5=0.6381966$ per offer. The ordinary service preserves the original location distribution, which also gives zero shift on a localized launch. The matched coherent comparison uses the supplied phase progression $E_m=(1-\cos(2\pi m/5))/2$, giving opposite shifts for the opposite kicks and a stationary zero-impulse arm. The tests distinguish attenuation from a rotating spatial phase. A physical moving-lepton energy requires an independently calibrated energy receiver on the same stock. [Recorded endpoint identity](../native_flight/README.md) · [Reconstructed bounds](results.json)

The upper and lower bounds are simultaneous at 99% for the simulated detector family, with a union budget of $2^{19}$. Each phase disk uses the realized admitted counts and includes local phase-coupling calibration error. The separately prepared site standards fix the zero angle, and the zero-stop cohorts check it with the same unit edge. The record uses seeded draws from the finite detector probabilities. Source formation is replayed from the archive at SHA-256 `417096da06d82981ba0088e27aa6ad47a8eddbd3fb2ce178bcd9ae26d21053aa`. The material rods, impulse probe and coherent aperture are apparatus inputs. [Formation archive](../../row_04/sphere_coincidence/formation.json.gz) · [Source receipts and held detector bins](records.json.gz)

Replay from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.common_recoil
~~~
