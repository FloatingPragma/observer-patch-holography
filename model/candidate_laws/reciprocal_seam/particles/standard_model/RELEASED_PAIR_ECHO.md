# Two clocked returns from one released pair

One receiver can register two returns from the same tagged weak pair on each of the two Level 13 circuits. Reversing the launch phase gradient reverses the dominant change in the measured range. A pinned pair gives repeat returns with no change. The two returns measure motion relative to a supplied network clock and two gateway heads. They do not establish physical distance, a proper rest frame or a native reflection mechanism. [Joint detector receipts](released-pair-echo.json) · [Replay](released_pair_echo.py)

The [held-receiver follow-up](HELD_VIEW_MOTION.md) tests whether two other receivers' records predict a new receiver and a later epoch, and gives an exact counterexample to reading the arrival head as a bulk bearing.

## The receiver and what actually returns

Use the registered 18-port and 30-port rings and the fixed side seam already identified on each. Keep that seam open throughout. Use only the target's two antisymmetric weak stocks. There is no colour stock, moving support, second target or replacement pair in this simpler control. The surrounding material wiring is limited to the specified ring and side seam. The two phases are conjugate preparations with the same initial position distribution, concentrated one gateway from the receiver. The release evolves with the same exchange-and-load generator between pulse interactions. The band preparation admits 99.50% for either phase on either ring.

First calibrate the receiver's two starting heads against the [earlier fixed-mount echo survey](NARROW_OPEN_RELEASE.md). An armed pulse launches at tick 0 or 96 and checks the two routed causal fronts at each subsequent gateway. At a station the echo gate checks for the two weak stocks occupying either of the two adjacent internal bonds on that route. It does not resolve which internal bond is occupied or reset the material. A hit immediately issues the return along the traversed route, carrying the pulse identifier. The first return for that pulse gives range $r$, half the elapsed round-trip time on the supplied clock, and the arriving head gives one bit of bearing. The antipode has an ambiguous head and is recorded as such. A miss is kept. Locations without an interrogated internal bond, including two stocks straddling a gateway, can go undetected.

The pulse is a controlled instrument, using one supplied optical tick per gateway and an explicit identification of that tick with one exchange-duration unit in this replay. It uses the causal front of the surveyed instrument, rather than replaying all multipath optical amplitudes while exchanging energy with the material. No native v3 reflection is inferred from those choices. The same-pair claim in this apparatus follows from a single tagged two-stock sector, with no creation or removal by pulses or free evolution. Both pulse records in a joint receipt come from one realization of that preparation. The launch and return timestamps specify the observed bin without reading simulated coordinates.

### Check that the two stocks are still bound

The local echo alone tests adjacency, not the bound energy line. A separate phase-resolved detector accepts the low band below 20 exchange units. On both open guides the band's top is below 18.001 and the next line is above 24.49. The detector is simulated as the corresponding binary spectral instrument. In one cohort check the band right after the first pulse. In another take both echoes and check the band after the second pulse. In the dominant one-hop first-echo bin the first-pulse check reports about 99.8% in the band. The joint results below use the final band check, without an extra band measurement between echoes. This identifies the same two stocks and checks binding at the two epochs statistically. It does not certify continuous binding on each realization between the echoes.

## What the observer recorded

Compare weaker coupling with local echo efficiency 0.25 using 4,194,304 draws per acquisition bank. All percentages in the last three columns use both-return receipts as denominator. Values give the two guides in order, 18 then 30 ports.

| Launch | Two returns per admitted release | Range decreased | Range increased | Final band check passed |
|---|---:|---:|---:|---:|
| Forward phase | 2.758% / 2.743% | 6.20% / 6.19% | **66.26% / 66.33%** | 99.816% / 99.803% |
| Reversed phase | 2.939% / 2.940% | **65.47% / 65.45%** | 7.32% / 7.31% | 99.843% / 99.843% |
| Pinned | 4.403% / 4.387% | 0% / 0% | 0% / 0% | 99.809% / 99.789% |

The most common forward track returns at ticks 2 and 100 on the same head. The clock assigns the reflection events times 1 and 98 and network ranges 1 and 2. The most common reversed track returns at ticks 2 and 96, first at range 1 then locally at range 0. These are comparisons in the replay's records. They do not estimate distance or speed in an emergent continuum. Turning off the echo gate gives no return despite the continued material evolution.

## What the echo changes

For a station aperture $P$, a positive echo has amplitude $\sqrt{\eta}P$. For the simultaneous heads the no-echo action is $I+(\sqrt{1-\eta}-1)\sum P$. Each positive branch still localizes the pair even when $\eta$ is small. The lower efficiency reduces the disturbance of the **whole ensemble**, not the disturbance conditional on two clicks. This is tested against a fresh cohort that receives only the late pulse, without even an unread early pulse. For moving preparations, the total variation between the two late reading distributions, including no echo, is **0.71–0.89 percentage points** at efficiency 0.25 and **25.9–27.1 points** at efficiency 1. In the pinned controls the apparent variation is below 0.05 points. A conservative simultaneous sampling allowance for those differences is 0.20 points, from a union bound over subsets of late outcomes and the compared banks.

The tag persists in this test, and the clock resolves a definite range change in the apparatus. To turn that into a physical velocity or rest test, the outstanding measurement is a tagged return on a native observer's calibrated local clock, with a range and bearing calibration that survives independent baselines and comparison across views. The earlier 60 fixed-mount echoes already reject treating their raw light-ticks as a universal carrier chord ruler. [Range calibration scope](NARROW_OPEN_RELEASE.md) · [Proper-clock and distance requirements](../../spacetime/DISTANCE_RECOIL.md)

From the RER checkout:

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B \
  -m model.candidate_laws.reciprocal_seam.particles.standard_model.released_pair_echo --verify
~~~
