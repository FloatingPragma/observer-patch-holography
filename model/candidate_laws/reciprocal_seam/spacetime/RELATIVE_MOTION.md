# Relative position and velocity from clocked receipts

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../coupled/ELECTRIC_READERS.md)

[The echo and clock follow-up](RADAR_STATIONARITY.md) tests distance against a held receiver, distinguishes two benchmark motion laws and applies a relativistic sign check to the charged-pair guide.

The calibrated aperture measures how the same prepared target moves relative to the observer. A tracking frame can keep both measured range and bearing fixed while a fixed frame records motion. In a separate material test, independent current readings predict the later detector positions of a released weak stock on a surveyed Level 202 guide. Opening the surrounding links sends about 80% of the tagged captures outside that guide at exposure two. The two tests identify different readings. [Position receipts](relative-motion.json) · [Tagged-stock records](https://github.com/muellerberndt/large-defect-collider/blob/65227738cf94125d9d795f996941efe260d80925/docs/LSS/data/birth-relative-motion.json)

## An aperture with its own clock and orientation survey

At each of five calibrated exposures, the observer measures two radial amplitudes and three signed angular projections of the prepared tag. A third radial amplitude and fourth angular projection are held out. The decoder uses those measurements and the lamp calibration to fit a position $x=r\hat n$ and a joint error ball. The displacement divided by the clock interval gives a mean velocity over four exposures. Each moving origin and each clock-driven axis rotation is registered before acquiring the target counts. In particular the tracking rule never uses the target's later bearing to update the axes. [Reader and error bounds](STATIONARY_TAG.md) · [Experiment](relative_motion.py)

| Source and observer | Change in bearing | Magnitude of mean velocity, guide units per tick |
|---|---:|---:|
| Parked source, fixed observer | ≤2.44° | 0–0.045 |
| Straight radial launch, fixed observer | ≤2.30° | 0.501–0.600 |
| Same launch, observer translates with the source | ≤2.35° | 0–0.044 |
| Circular motion, fixed observer | 52.77–57.42° | 0.710–0.795 |
| Same circle, axes track at the registered rate | ≤2.52° | 0–0.045 |
| Same circle, axes turn at half that rate | 25.10–29.74° | 0.343–0.428 |
| Parked source, axes turn at the full rate | 52.78–57.42° | 0.709–0.794 |

The straight-launch range increased 2.177–2.229 guide units in the fixed frame. The translated frame's range change lies between −0.032 and +0.042. Fitting the first two acquisitions predicts all nine held positions for the parked, straight and co-moving arms. The circle is a useful distinction: the value above is displacement divided by time, which measures the chord rather than the distance travelled along the arc. A parked source looks angularly mobile if the calibrated axes turn. The commissioned clock and the supplied target trajectories are part of the controls.

In the common locally flat chart used by the instruments, if $b$ is the observer's position, $R$ maps the fixed coordinates into the observer's axes, and $x$ is the tagged source position, the observer reads $x'=R(x-b)$. Thus $\dot x'=R(\dot x-\dot b)+\dot R(x-b)$. Matching $\dot b$ to the source velocity cancels translation in a nonrotating frame. Tracking instead cancels the angular term for the circular source. This identity concerns registered simultaneous acquisition epochs in the laboratory chart. Identifying an inertial physical frame requires a clock, a reference survey and a momentum comparison on one native excitation.

## Tagged material motion on Level 202

Strict formation 4293383343 supplies the source and authenticated geometry. The separate release first follows one weak-down stock to station 1,431,127,805, port 2. It is accepted with probability about 1.38% per trial. Preparing the envelope and a signed phase gradient uses supplied splitters. The material guide contains 30 named native ports and leaves the surrounding bonds held. An all-upper stock preparation is the exchange reference. Each terminal survey returns the address of the one weak-down reading. The fixed and translated readers use separate simulated cohorts. [Birth-centroid preparation](https://github.com/muellerberndt/large-defect-collider/blob/65227738cf94125d9d795f996941efe260d80925/science/birth_centroid.py) · [New calculation](https://github.com/muellerberndt/large-defect-collider/blob/65227738cf94125d9d795f996941efe260d80925/science/birth_relative_motion.py)

| Phase gradient | Fixed-frame mean velocity | Frame advancing one port every two exposures |
|---|---:|---:|
| Zero | −0.016 to +0.017 | −0.517 to −0.483 |
| Forward | +0.483 to +0.517 | −0.017 to +0.017 |
| Reverse | −0.516 to −0.483 | −1.017 to −0.984 |

Velocities are ports per exchange exposure. Before release, independently booked signed current detectors on the two alternating sets of links read **+0.50008** and **−0.50012** in the opposed arms. Those readings and the initial position predict all 12 held position measurements at exposures two and four. A Fourier implementation independently checks the finite unitary's capture probabilities. The largest possible velocity error from wrap across the coordinate cut during the test is below $2\times10^{-7}$ ports per exposure. [Signed currents, held positions and confidence intervals](https://github.com/muellerberndt/large-defect-collider/blob/65227738cf94125d9d795f996941efe260d80925/docs/LSS/data/birth-relative-motion.json)

With the surrounding links open on the 552-port neighbourhood, the same forward launch puts **79.898–80.123%** of the captures off the guide at exposure two. The zero-phase arm puts **71.615–71.840%** off the guide at the same exposure. A stationary or translating centroid on the held guide does not describe those off-guide detections. A physical particle trajectory still needs the calibrated aperture to recognize those same stock-dependent events and record them on an independent observer clock. A zero guide centroid velocity alone supplies neither a physical mass nor a momentum measurement in a reconstructed inertial frame.

## Replay

```sh
# In reverse-engineering-reality
python3 -B -m model.candidate_laws.reciprocal_seam.spacetime.relative_motion --verify

# In large-defect-collider
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B science/birth_relative_motion.py --verify
```
