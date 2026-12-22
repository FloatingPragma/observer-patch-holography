# Unison Weave

**The same comparison settles a load and turns the hand that a neighbour can later read.** Within the calibrated response model, observers' signs distinguish changes in all twelve local port directions. Their later field readings carry a scalar effect. The raw seam turns fail the gauge paper's test of how a connection evolves.

[Start with the OPH design constraints](DESIGN.md) · [Paper review](PAPERS.md) · [Lean proof](Agreement.lean) · [Law](law.py) · [Measurement plan](PLAN.md) · [All eight records](records/) · [Receipts and checksums](manifest.json) · [Download](https://floatingpragma.ai/experiments/lss202-data.html#data-weave)

Weave is a candidate. [Unison Arc](../unison/round_screen/README.md) remains the reference. The two use different sign and impulse rules. No benchmark standing changes here.

## What changed

1. Keep Arc's random opening (load weights 1, 5, 1), appointments, two readings of each seam, corner meters, version delivery and stop. Use the icosahedral cell with its twelve ports and proper rotations. Three gateways are a triangular face. A fixed four-colouring of mesh corners and the XOR of the two ends assign one of these three directions to each seam. The five-level representation, assignment, preparation, staggered sign analysers and numerical calibration specify this candidate.
2. At each comparison use the same difference z = √s (lo−hi)/2 to split the odd remainder and to turn the two hands by opposite angles about that port. Exchange the turned hands when a solitary load difference moves. A double meeting a vacancy removes both differences without an exchange.
3. The central hand phase advances by π/6 per active write. After all its contacts a home that changed load at any visit reads the scheduled binary projector and prepares the initial hand again. For each move multiply the ordinary impulse by the sign at the gaining home, including strict repairs. Then read the rate and finish the existing drift and closing measurements. The sign precedes the rate. Final delivery and the private seal are separate.

The contrast cancels the shared scalar position and is independent of its noisy mean. The hand can affect the measured field. This construction has no feedback from that scalar position into the comparator angle. It does not yet unify the dynamics of a gauge connection, a proper clock and matter.

## What the receivers can check

No pulse, mirror or auxiliary laboratory was launched. All eight booked spheres settled. Home 0 and the last home received identical active histories on each sphere. Each kept its own delivery and seal. Counts below sum **origin writes per run** and individual triggered signs. They have no SI calibration.

| Level | Homes | Runs | Active writes | Strict repairs | Signs |
|---|---:|---:|---:|---:|---:|
| 1 | 80 | 4 | 64 | 42 | 1,165 |
| 2 | 320 | 4 | 1,111 | 172 | 12,312 |

One L2 run lasts 934 writes. Keep the shorter-run comparisons alongside pooled results. The original [plan](PLAN.md) separates exploratory L1 from L2. The detailed response, clock, propagation, endpoint estimation and volume analyses are follow-ups using these same records.

| Question | Reading or implication | Limit |
|---|---|---|
| **1 · Fair repair and consensus** | [Argument and controls](CONSENSUS.md) for fresh symmetric contrasts and legal orders. The completed-record entropy comparison uses an explicit nonsingle budget. | Ballots, indexed outcomes, reference measure, enrollment and stage order matter. Sharp signs precede reset. Meter readings are unsharp. |
| **1 · Charge balance** | [Ordinary transfers](CONTINUITY.md) balance every local load change. | Signed impulses fail 8,162 interior balances even though the whole-sphere total always passes. A charge specified by load alone cannot have this signed current. |
| **2a · Entropy stationarity** | [Four-home comparison](GATE.md) on 582 Weave and 2,192 Arc cases. Fair splitting saturates the finite information bound on this reader. | The independent area and fixed-volume hypotheses of the gravity theorem remain open. |
| **2a · Local gauge forcing** | [The four hypotheses](GAUGE.md) hold on the [generated reversible current](ALGEBRA.md). The [ideal probability table](HANKEL.md) has rank 24. [Cell symmetry completes three directions to twelve](EXTENSION.md). | The rank theorem assumes a sole carrier across the cut. Only two archived signs meet the exact three-write preparation. The five-level hand alone gives no finite bound on the continuous meters or growing logs. |
| **2a · Recorded hand responses** | [4,187 L2 signs](RESPONSES.md) test twelve calibrated directions after four quiet writes. Every one-port phase erasure scores worse. [Two carried paths include a pentagon](GAUGE.md#two-pentagons-in-the-carried-paths). | The local inverse is model-dependent. A single write uses three random angles. The final analyser alone has rank seven. |
| **2a · What moves** | [Earlier turns survive transport](TRANSPORT.md) until read. Distant signed scalar gain is 0.988 ± 0.021 on L2. [A single load path](MINORITY.md) can be followed until removal. | The instantaneous link interpretation fails all 1,159 Wilson comparisons. No freely moving stable species, Standard Model charge spectrum or propagating gauge field is established. |
| **2a · Calibration** | [Pin and precision](PIN.md) are estimable in the instrument model. [Rate forecasts](FIELD.md) use learned endpoint responses without a round chart. [The hand phase](CLOCK.md) can be fit. | The specified L2 increment gain misses unity by 2.53 standard errors. The fitted hand extrapolates poorly across long gaps. A classical conditional scalar model remains available. |
| **2b · Common world** | [Weighted causal intervals](DIAMONDS.md) bound the error of a fixed-rate four-volume reading even if individual events have unequal weights. | A holographic event correspondence, two independent channels, proper clocks, expansion and a common entropy–area comparison remain open. [Cosmology tests](COSMOLOGY.md) |

The [restoring comparison](RESTORING.md) separates the position gain from the force on later rates without using the round chart. Weave level 2 excludes zero restoring response under the stated instrument assumptions. The distinction disappears when the longest history is removed.

### What the alternative hand models test

The [sign reader](hands.py) uses the contrast, reset mask and transfer path before opening the sign values. [Scores](hands.json) include unchanged, moved and long-lived paths. On L2 the full model gains 4,444.11 nats over leaving hands in place and 1,411.14 over reversing the ordered pulses on each traced path. The reversal is a conditional control. The sign-only approximation replaces each magnitude by its conditional mean. It does not integrate out the magnitude. The fixed-home two-level clock assigns zero probability to 375 observed signs. A clock carrying only its age along the moving path assigns zero to 422. Other two-level models with auxiliary memory are a different question.

## Reproduce

From the repository root with Python, NumPy, SciPy and pytest installed, verify both receivers and optionally regenerate all three files per sphere in a temporary directory. The stored records remain untouched.

~~~sh
python -B -m model.candidate_laws.unison_weave.law --regenerate
python -B -m pytest -q model/candidate_laws/unison_weave
for reader in algebra hankel extension_check hands response loops clock field edges forecast diamonds minority transport continuity gate
do
  python -B -m model.candidate_laws.unison_weave."$reader"
done
~~~

The readers regenerate the analysis files or print exact checks. [Pin calibration](PIN.md) additionally uses the eight L1 and L2 Arc folders from the unlaunched release. No simulation state, later seal signs or hidden hand amplitudes enter the reported predictions.
