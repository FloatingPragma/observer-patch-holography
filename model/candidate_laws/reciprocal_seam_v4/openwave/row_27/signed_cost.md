# Can the end observer distinguish two pulses at matched exchange cost?

**Observer 480 distinguishes the preparations at count 18. The mean active cost on every individual contact agrees, including after the pulse.** The first response still arrives at count four in both trials. This is a test of how the material signal changes shape.

[Direct port replay](signed_cost.py) · [Raw rates](signed_cost.json) · [Checks](test_signed_cost.py) · [Source calibration](../row_26/boundary_signals.py) · [Calibration readings](../row_26/boundary_signals.json)

## 2a · One signed exposure at 291

Use the [Level 4 bridges](../row_26/shared_relays.md) 291–290–481–483–480 on release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups. Use the common reference and the maximum-entropy control from mixtures of the ten stationary lines in the source calibration. The control matches the reference after discarding either end at either layer origin. Replacing the sender's colour loses the distinction.

On separate copies apply the [native colour exposure](port_pulse.md) exp(±iπP/6) to 291 just before release, or leave it idle. Assume an address limited to that sender, with the rest preserved. A common pulse across all five leaves either preparation unchanged. Start each holder's continuing count at release, A first. At one stop 480 tests the same transported port P. Keep every result. The chart correction, address, alignment, terminal analysers and horizon are supplied. No further pulse is applied.

The source matrix uses the signed hit differences at 4, 6, 10, 12, 14, 16, 20, 22 and 24 plus normalization. It expresses the count-18 response as a linear combination on those ten calibrated lines. The coefficients use the law's count-18 responses to the calibration lines. Neither mixture's count-18 reading enters its prediction. This is a retrospective holdout of a mixture reading, with later stops used. The replay propagates the two signed arms separately, using the complex port in its native frame.

| Preparation | Plus hit | Minus hit | Predicted difference | Observed difference |
|---|---:|---:|---:|---:|
| Reference | .339891947 | .327481481 | .012410465 | .012410465 |
| Maximum entropy control | .341793409 | .325553187 | .016240222 | .016240222 |

The two signals differ by .003829757. Error ≤.00001 per raw hit leaves a gap above .00378 at the withheld stop. The sum of the nine absolute reading coefficients is below 4.625. Including the measured stop and 10⁻⁹ for numerical and receipt precision gives a prediction check within .000113 per preparation at fixed calibration. These are required resolutions. Idle hits equal 1/3. An orthogonal analyser reverses and halves the signed difference. An unbiased analyser returns 1/3 on both arms. These controls follow from common colour symmetry around P.

## What both active pairs pay

Measure each active pair separately on fresh copies. Repeat a colour question just before and after its visit in one randomly chosen common basis among [four calibrated bases](../consensus/duration_source.md#two-ways-to-weigh-the-same-release). The repeat frequency r gives odd probability w = 3−4r even for disturbed inputs. Each odd contributes π/2 to the [contact generator](../../SPEC.md#the-local-comparison). The four internal electric readings 2,3,4,−1 contribute 30/108 = 5/18 each count in total. All colours have the same charge. The port neither changes it nor moves electric flux.

At visit 18 the two repeats on 290–481 and 483–480 give .692638089 and .693943187 on both preparations for either sign. Idle gives .694030989 on both links. The mean internal price in radians for this visit rises from .981105117 to .990408640. Absolute repeat errors .00001 cost at most 4π × .00001 per visit price, or twice that for a difference. This resolves the rise. It cannot by itself prove exact equality between preparations.

### Why equality holds at every visit

Any later odd test pulled back through the exchange layers is invariant under a common colour rotation. So are the initial mixtures. For this test average the pulse axis uniformly by conjugation. This averaging is a mathematical identity for the expectation. On one colour the resulting channel preserves the identity and acts by one scalar λ on the eight traceless directions by irreducibility. Its trace as a map on matrices is the squared modulus of the pulse trace, hence

    1 + 8λ = |2 + exp(±iπ/6)|²,      λ = (1 + cos(π/6))/2.

Thus the test sees λ times its idle mean plus 1−λ times the mean after replacing the sender by a uniform independent colour. The latter means agree because discarding 291 gives the same remaining register. Each idle pair also agrees because it lies inside at least one common four-holder marginal at both layer origins. Sweep stationarity repeats these origins. This proves equality for the ideal matched mixtures at every single visit. The numerical control approximates the matching constraints. The replay checks both signs, both active links and the uniform replacement through 24 visits. Earlier measurements can disturb the following trajectory.

## 2b · Scope

The calibrated contrast distinguishes histories with matched local active prices. The price omits the common held exterior, controller work and preparation cost. Equal exchange means do not imply equal total stress or all multi-time correlations. No proper clock rate, gravitational delay or bent light bearing follows from a difference at one stop.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.signed_cost"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_signed_cost"
~~~
