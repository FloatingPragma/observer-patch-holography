# Can one recoil ruler weigh both triples?

**The nine ranks retain their joint signal and the neutral core retains its sign after the impulse.** This holds at every subsequent wait on the monitored one-gap guide, including all outgoing frequencies. The neutral line has greater small-impulse inertia. **No common positive relativistic mass shell gives both recoil records on this guide**, even if observers choose a different conversion from dial to momentum at every setting. The mismatch is very small. Its sign follows from exact arithmetic.

[Initial plan](DESIGN.md) · [All-wait extension](FOLLOWUP.md) · [Proof and resolution](PROOF.md) · [Receipt](receipt.json) · [Tests](test_shared.py)

## An independent reference for the weak stock

Use the ten [enrolled gates](../../row_02/charged_recoil_grating/closed-enrollment.json) at Level 202 radius 7904. The release is `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Number the [stopped ring](../return_threshold/README.md) from 1557806145 through 1557806850. The latter reads the incoming current on 9→0 and checks its leg 1557806862. The hand at 1557806863 and 1557806861 gives exchange exposure by the probability sin²(τ/2) of a neutral transfer on a separate copy. The common exposure and the electric duty a are supplied. No ballot rank times the experiment.

In a fresh calibration put a negative lower L at 0, a vacancy at 1, an upper U at 2 and the three balancing colours at 3, 4 and 8. Leave all other slots vacant. With incoming reading b=3/2 in electric thirds, the ten signed prefix readings sum to zero. This is a sharp gradient on the ring. To compare U with L swap on contacts 1, 0 and 1 in succession, where contact j joins j and j+1. The third slot holds the other weak label. Use only the first contact, 0–1, during the dwell and retain the field prices on every seam. For L the active link reads b−3 on the left placement and b on the right. The left minus right price is a(1/2−b/3). For U the price difference is zero.

On left launches the right probability at exposure τ is R=(1−cos(τ√(1+δ²)))/(2(1+δ²)), where δ is that difference. A coherent equal launch gives the signed left-minus-right probability −2δR. Both labels transfer with certainty at π when balanced. Changing b to 1 or 2 gives opposite signed imbalances for L and no imbalance for U. The receipt also retains 1/2 and 5/2, the two integer turns from the balanced reference. These are calculated probabilities from [registered writes](../../../electric.py) on commissioned copies. The coherent preparation and parked faces are explicit assumptions.

On a uniform vacancy path at balance, either weak label sees constant diagonal prices and hopping −1/2. Its kinetic gain is exactly 1−cos k. If these two gains were measured at common physical momentum and satisfied the same mass shell, their rest difference would vanish. This would provide a recoil reference independent of a charge-dependent energy zero. The dimer establishes the balance condition. Extending the path and identifying this line with the free products of the stopped reaction require further premises.

## Which members are still together?

The [OW-13 source](../../row_13/uniform_source/README.md) motivates three alternating triples on the nine occupied ranks. Each has two colours and one weak label. N has one upper and two lowers, P one lower and two uppers. The exterior station supplies the complementary label. The charge sign comes from the two outward readings across each interval. The centre is the fifth occupied site determined before any charge is read.

Use the one-gap continuation of the [rank motion apparatus](../rank_motion/README.md), at zero pressure difference, with the same occupancy and alternating tests. Launch its lowest line at rest. Give each of the nine loads the same phase increment k/9 per position. Include both signs of k at 0 and the first three multiples of 2 atan(1/10). Retain all modes after the impulse. The following bounds cover every subsequent exposure in this monitored comparison.

| Electric duty | N joint score above | P joint score above | N central charge above | N last shell below |
| --- | ---: | ---: | ---: | ---: |
| 1 | 7.8642 | 7.4504 | +0.21066 e | −0.0001364 e |
| 1/2 | 7.6998 | 7.8622 | +0.18300 e | −0.0001034 e |

The adjacent shell is positive and all four outer shells are negative. The same fixed exchange detector uses weights (8,1,8) for the minority triple on both charges, every gap and both duties. The independent-fragment ceiling is 7 under the [assignment and interference conditions](../return_threshold/PROOF.md#independent-fragments). Copying just the minority location immediately before comparison lowers the score to 6 without changing the charge readings. Randomizing that location uniformly gives zero mean charge in each neutral group, as does a vacancy. Their squared group charges distinguish them. The detector does not infer a joint object from the mean profile alone.

These results concern the prepared, continuously monitored rank channel. Its width, alternating tests and initial line filter remain imposed. The bounds include the excited lines of that channel. They do not cover loss of the monitor, unrestricted breakup or ejection of the companion. The [sphere release](../../row_13/contrast_floor/AUDIT.md) has different hypotheses. No free binding proof transfers between these instruments.

## Why the mass ordering remains conditional

* **Stationary comparison.** The two cheapest integer turns give the same positive N minus P chamber release, 0.05100678 at full duty. The balanced P guide instead needs b=−3/2. An integer-current pickup into this sector must start from a half-integer N return. Every such N has a negative middle group in the stopped or held monitored ground line throughout the specified duty range. At b=0 the stopped middle reads +0.638071 e at full duty. At ±1/2 it reads −0.047421 e. The same-chamber release cannot be combined with the balanced motion and positive profile by identifying the labels alone.
* **Motion.** Leading inverse curvatures give N/P inertial ratios 1.09458946 and 1.04822368. With equal physical momentum and a common positive shell the ratio of the larger P kinetic gain to the smaller N gain must decrease with impulse. It increases here, including at arbitrarily small nonzero dials. The held relative rise over the first dial is about 6.44 × 10⁻¹⁵ at full duty. This is an exact finite-model discrepancy. No such resolution is claimed for a sampled instrument. Even a separate common ruler for one composite and the weak reference fails its held third comparison.
* **Open premise.** A low-momentum effective inertia remains possible. To infer free masses directly, two bodies identified by the same joint tests must exchange a measured equal and opposite impulse without a guide retaining momentum. Compare their kinetic gains on the same hand and repeat at another impulse. Measure the companion and return work on the same preparation. A release that changes the profile, deposits unmeasured recoil in the supports or loses the constituent tags cannot supply this link.

This is an exploratory check of [OW-14](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L116). It supplies no species assignment or grade change.

## Replay

From RER with Python, NumPy and SciPy, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_14.independent_mass
python3 -B -m "$m.read" --verify
python3 -B -m unittest "$m.test_shared"
~~~

The replay hashes the deposited manifest, gate and monitored source records. It uses no code or numerical inputs from the other motion calculation. The printed line probabilities are numerical diagnostics. The decisive signs and the all-wait margins use integer or rational bounds.
