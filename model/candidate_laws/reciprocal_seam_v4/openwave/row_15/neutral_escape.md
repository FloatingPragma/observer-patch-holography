# Does the price comparison depend on neutral order?

**The neutral sector can reverse the count-20 comparison.** For the N launch with minority A the split response exceeds the compact response by 1.591 radians per sweep in the uniform sector. In the zero sector the split is lower by .522. P retains a positive difference in all three sectors for every matched minority preparation.

[Joint frequencies](neutral_escape.json) · [Calculation](neutral_escape.py) · [Integer bounds](test_neutral_escape.py) · [Original probe and calibration](escape_price.md)

## When to read the neutral question

Repeat the [same experiment](escape_price.md#same-launch-different-terminal-reports) on the twelve holders from 1557806156 through 1557806862. Use the same six inputs, four continuing counts per sweep including waits, exterior, faces and electric writes. These are simulated follow-ups on Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.

At 20 on both the free and the one-probe trials, measure the [conserved neutral comparison K](companion_shift.md) **before** asking the split or compact question. Resolve only K, leaving its full eigenspace coherent. Require the selected sector as well as the original report. A sector miss is a miss on the joint question. Thus all probabilities in the calculation are per original attempt. In the unread control, still measure K but pool the answers.

There are six orders of two uppers and two vacancies on the four zero-charge seats. At every electric layout project the neutral ranks onto one of three spaces.

* K=1 is the uniform sum of the six orders, of weight 1/6 at release.
* K=1/3 is odd under interchanging the two species everywhere, of weight 1/2.
* K=0 is the remaining space, of weight 1/3.

These weights hold on the whole launch span because each term starts in the same order, vacancy, upper, upper, vacancy. Across unlike charges the ordered neutral ranks travel unchanged. A neutral contact only permutes them coherently. Every sector projector commutes with every rank permutation and with the electric price. Hence each also commutes with the visits, their duration derivatives and each binary probe. Choosing the sector at launch and counting failures gives the same joint answers. This alternative preparation no longer has fixed initial vacancy positions.

The compact condition accepts all six orders at each of four charge layouts, so an unread K record leaves the compact means unchanged. The split accepts **one** order at each of sixteen charge layouts. The two middle neutral ranks must be the vacancies. This projector does not commute with K. In the uniform sector, any permutation fixes the order amplitude, the same mechanism tested on the [five-cell guide](../row_30/neutral_clock.py). Here requiring the actual vacancies instead of accepting every neutral order on those same layouts multiplies both the hit rate and the duration numerator by exactly 1/6. The quotient is unchanged. The charge pattern and two colour determinants are still required. Recording vacancies first would give another instrument.

## Split minus compact, in radians per sweep

Use the [same finite exposure derivative](escape_price.md#why-a-single-sharp-comparison-suffices) with the sector and report in the stated order. Keep the input density fixed for the two terminal questions. Integer tensor inequalities give the following nominal bounds on the rounded frequency banks, including coherent choices inside each class.

| Sector | Every N | Every P | Any classical mixture of the classes | Lower joint hit rate, per billion |
|---|---:|---:|---:|---:|
| 1 | >1.029 | >.119 | >.119 | 19 |
| 1/3 | >.533 | >1.248 | >.533 | 540 |
| 0 | Both signs | >.323 | Both signs | 1,000 |
| Recorded but unread | >.090 | >.779 | >.090 | 3,400 |

In the zero sector, N with minority C gives +1.492 while minority A gives −.522. On the original apparatus with no K measurement the latter gives +.431. Inserting K changes the split experiment. On free copies with K measured only at 20 the compact question can come first. Its [support bound](../row_13/intact.md#why-the-terminal-geometry-suffices) still excludes contributions with an earlier completed count showing adjacent vacancies between neutral charged groups. This statement does not transfer to a sector selected at launch with different initial vacancy positions, or rule out other forms of breakup.

**Even independent launch choices** within a class can be compared in some sectors. In K=1 every N split response exceeds 11.47 and every N compact response is below 11.25. In K=1/3 the analogous thresholds are 11.63 and 11.39 for N, 12.69 and 11.71 for P. In K=0 the P thresholds are 12.67 and 12.60. In contrast, K=1 admits a P split below 11.95 and a separately prepared P compact above 12.10. This last reversal uses different minority inputs. It does not contradict the matched P bound.

Allowing 2×10⁻¹² total absolute error per binary frequency, including calibration and rounding, the [quotient error](escape_price.md#resolution) is below 389 × 2×10⁻¹² divided by the tabulated rate minus 14×10⁻¹². Even the rarest row loses less than .041 per quotient, leaving a difference above .037 for the matched uniform-sector mixture. The other rows lose less than .0015 per quotient. These are sensitivity requirements, with no demonstrated trial precision. A finite duration response of a selected transition does not determine the conserved price of a free body.

## How much identity does a sector record cost?

**Making a permanent record of K cuts the best exact recovery probability by more than a factor of four.** Use only the free trials at 20. On a fresh copy ask the [compact question](../row_13/intact.md#what-the-three-pairs-contribute) with one yes/no flag and preserve the charge layouts, their writes and all neutral alternatives coherently on yes. Compare two schedules. In the first, keep this whole output for the decoder. In the second, also record K classically, supplying its value to the decoder. No earlier probe or layout record is made. The task is to return an arbitrary private superposition of all six launch labels exactly on a success flag, including its correlations with a reference. The decoder receives only the indicated output and flags.

Write X for the unnormalized compact output map and Xₖ for its projection into sector k. The [free frequencies](neutral_escape.json) measure Qₖ=Xₖ†Xₖ. The [original compact rate](escape_price.json) measures H=X†X=Σ Qₖ. With the same error allowance as above, the [integer checks](test_neutral_escape.py) give

    .044 H < Q₀   < .882 H,
    .019 H < Q₁/₃ < .918 H,
         0 ≤ Q₁   < .472 H.

Thus both nonuniform sectors are present on every compact input. In K=1 only four directions remain. The compact report keeps four charged layouts, one even colour ray and one uniform neutral direction per layout. The first four columns have a positive definite Gram matrix. The N and P restrictions each have rank three, so their output spaces intersect in exactly two dimensions. Some coherent cross-class inputs never pass K=1. Even a successful uniform-sector result can give the very same normalized output from either class.

| Coherent input to the decoder | Guaranteed exact recovery per billion original attempts | Upper bound per billion |
|---|---:|---:|
| Whole compact output with K left coherent | 570 | <572 |
| Recorded K=0 branch | 100 | <102.5 |
| Recorded K=1/3 branch | 39 | <40 |
| Recorded K=1 branch | 0 | 0 |
| All recorded branches combined | 139 | <142.5 |

For any full-column-rank map Y in the table, a receiver with calibrated complex amplitudes can apply the contraction √p (Y†Y)⁻¹Y† at any p≤λmin(Y†Y). The composite map is √p I, so every label returns with probability p per original attempt. This is a capability bound. The binary probabilities alone do not calibrate the output phases or implement that receiver.

Conversely every successful Kraus operator composed with its input map must send each input vector to a multiple of itself. Otherwise the returned density could not be the required pure ray. Applying linearity to pairs of basis vectors makes each multiplier constant. Summing the squared multipliers within one branch gives p I≤Y†Y by contractivity. A classical sector record forces the success maps to add as probabilities, even when the decoder ignores that record. The three separate ceilings therefore add. Erasing a coherent mark before any copy escapes is outside this control.

The tests use exact minors of the reconstructed integer matrices. Absolute error 2×10⁻¹² per raw probability changes a six-input effect by less than 32 trillionths in operator norm. The conditional inequalities after multiplication by 1,000 have margins above 70,000 trillionths, exceeding 32 × 1,918. For the recovery rates, the positive minor tests and the negative determinants witnessing the upper bounds each allow 100 trillionths of extra margin. Exact recovery assumes the decoder knows the actual complex map. A miscalibrated decoder need not be lossless. Recovering a label from a selected output gives no rest price or general binding guarantee.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.neutral_escape"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_neutral_escape" "$p.test_escape_price"
~~~
