# A four-outcome entropy test at 1104

**2a · Measured source.** The two registered tree surveys leave a cell of fourteen equiprobable primary records when the first tree's signed fields are held fixed. Return counts at 1104 alone on the second tree determine arbitrary mixtures of the four remaining field words. The measured probabilities predict the single-load frequency of observer 0 on matched primary copies. Its slope determines the Shannon variation in this cell.

**2b · Gravity test.** A transfer preserving both mean electric work and one late return probability changes that entropy to first order. Even an arbitrary function of those two means cannot supply the needed area if this transfer also preserves measured proper volume. A second receiver resolves it. The proof predicts a necessary area contrast at matched volume. Physical identification of the region and the two geometric readings remains open.

[Exact enumeration and detector replay](ceiling.py) · [Full law and counts](ceiling.json) · [Independent controls](test_ceiling.py) · [Lean identities](Ceiling.lean)

## Record selection and visibility

The [tree experiment](../echo/PLAN.md) registers Level 202 v5 job `20261216-v5-r13952-02`, seed 2026120202, shot 0, manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a` and central catalogue SHA-256 `7ab257139a326d23012a7b8a96458d09ebfa4bfb096f085501513b041b12b696`. Add 1,597,150,000 to the fifteen short names. The archive supplies one joint realization. We use a prepared replay with those homes, the first reported load and charge at each, zero incoming electric links, and the sixteen measured contacts in the registered order. A positive single has representative colour 1. The sharp load and charge process is independent of this choice since the only moving primary comparisons exchange unequal loads or split an empty and a double. This conditions on local openings and enrollment. It makes no claim about the probabilities of external histories.

In zero-based order the early tree omits edges 11 and 15. Keep the early signed word inferred from [arrival counts](../echo/train.json) under the two-contrast calibration. The late tree measures both remaining fields, $-3J$ at 790→796 and $-4B$ at 1114→1117. Neither tree is a chronological prefix. The public additional word $g$ is the first owner's incoming load at contacts 7, 9 and 10, at 785, 1106 and 1118 respectively.

| $J,B$ | Possible $g$ | $d$ | Conditional probability | Total electric work |
|---|---|---:|---:|---:|
| 0,0 | 122 212 221 222 | 4 | 4/14 | 19/18 |
| 0,1 | 122 212 221 222 | 4 | 4/14 | 35/18 |
| 1,0 | 122 212 221 | 3 | 3/14 | 14/9 |
| 1,1 | 122 212 221 | 3 | 3/14 | 22/9 |

**Proof of the count.** Across all sixteen contacts branch on equal loads with weight 1, unequal by one with two placements of weight 1/2, and strict with two charged orientations and two recorded coins of weight 1/4 each. The outgoing first charge minus its incoming charge is the oriented field. [The rational replay](ceiling.py) matches the keys and squared amplitudes of [the primary law](../../../../dynamics.py) on all 1,536 records. There are 1,150 terminal label and field pairs, 432 signed words and 184 early projections. `words` lists every field array and its probability numerator over 8192. The probabilities need not be equal globally.

In the observed early cell the negative single among 785, 1106, 1118 and 796 is at exactly one of these four before edge 11. The value 222 places it at 796. Then 790 and 796 both have load one, forcing $J=0$. In the other three positions 796 has a double and either placement is possible. Edge 15 permits either value of $B$. Each listed joint record has a unique retained history with eleven fair placements and no strict splits, giving mass $1/2048$ and acceptance $7/1024$. The catalogue matches $J=B=1$, $g=212$ including every incoming and outgoing charge. The same $g$ is readable from the three terminal loads. Removing any digit merges two alternatives when $J=0$.

The empirical region here consists of the two extra field coordinates, with the three outside monitors as an additional register. Fully measured fields alone leave $g$ unresolved. On fresh field-tag trials every history with given fields uses exactly the same preparatory labels and transfer. A redistribution between 221 and 212 at fixed fields can therefore change observer 0's load frequency invisibly to every such probe. The primary comparison is essential.

## A stationary reference and an independent one-home prediction

Write $i=(J,B)$ and $q_i=d_i/14$. Reweight the four outcomes on fresh selected copies, retaining the conditional primary distribution within each. Every nearby normalized direction exists by thinning matched cohorts, without biasing a repair coin. Uniformity within each field word gives exactly

$$
 H(i,g)=H(r)+\sum_i r_i\log d_i
      =\log 14-D(r\Vert q).
$$

Thus the ceiling is attained at the reference selected by this preparation. The completion contribution is the conditional entropy of the actual three load reports in nats. This is the diagonal case of [`directSumEntropy_eq_bulk_add_edge`](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean), with the central Shannon term counted once. It describes this finite algebra. It gives no communication rate or identification with all exterior entropy.

Put $p=\Pr(J=1)$ and $L=\log(4/3)$. Observer 0 (1118) reports a single at contact 10 with probability $1/4+p/12$. At 796 the single probability before contact 11 is $(1-p)/4$. At the reference,

$$
 \delta H=L\,\delta p
   =12L\,\delta\Pr(1118\text{ single})
   =-4L\,\delta\Pr(796\text{ single})
   =2L\,\delta\mathbb E[E_{11}^2/18].
$$

These are conditional comparisons on copies. Selecting on a later outcome does not cause a change in an earlier load. The total [electric work](../../../../SPEC.md#electric-work) $W=19/18+J/2+8B/9$ includes an independently variable contribution. A proportionality of $\delta H$ to $\delta\mathbb E W$ fails on the full cell.

## Anonymous mixtures from three frequencies

On separate copies prepare the late tree with the selected fields, tag 5 at 1104 and background 1. This fresh one-tag release replaces the primary stocks. After its first active visit 1104 counts subsequent visits to its only neighbour. There is no elapsed-time interpretation. At visits 10, 11 and 12, on independent copies, measure the probability of holding 5. Calibrate the same three frequencies on each of the four pure field words. Stack those rows under a row of ones to form $M$. The three anonymous cohort frequencies with normalization give $Mr$. Three binary frequencies are minimal for linear recovery on the full probability simplex.

The native sector calculation agrees with independent 160-bit interval propagation of the [tree gates](../echo/forward.py) within $10^{-12}$. The determinant lies near $-0.000795670896$ and $\|M^{-1}\|_\infty<68$. Visits 4–6 also suffice algebraically but give a determinant near $-1.15\,10^{-11}$. The later settings were chosen after inspecting conditioning. The numerical brackets in `interval_check` use `[lower, upper, denominator]`. The replay also checks the previously recorded pure 11 return counts at visits 9–13.

At each setting simulate $2^{46}$ independent binomial trials. For 74 frequencies Hoeffding's union bound gives failure probability below $8\,10^{-14}$ for tolerance $\epsilon=5\,10^{-7}$, conditional on the preparation and calibration. The measured inverse norm is below 69. Calibration error on a probability vector and mixture error cost at most $2\epsilon$, giving component error $138\epsilon$. The reference estimates $(0.28571625,0.28571284,0.21428614,0.21428477)$ agree with $q$. The corresponding log error bound is $-\log(1-138\epsilon/\min q_i)<0.000323$. This budget excludes the separate initial field selection. Sampling uses the interval midpoints rounded to machine precision.

Fit only visits 10–12. Predict two new terminal frequencies at sender visit 13, one at 1104 and one at 1118. Their tolerance is $278\epsilon$ since the four errors sum to zero. Also predict the two primary single-load frequencies from separate cohorts, tolerance $70\epsilon$. All 28 comparisons pass. These are simulated checks of inference on the specified law.

| Cohort | 1104 at 13 | 1118 at 13 | 796 single | 1118 single |
|---|---:|---:|---:|---:|
| Reference | .336688 | .014925 | .142857 | .285714 |
| Correlation + | .327868 | .014564 | .142857 | .285714 |
| Correlation − | .345508 | .015286 | .142857 | .285714 |
| Equal work + | .352722 | .017128 | .127232 | .290923 |
| Equal work − | .320655 | .012721 | .158482 | .280506 |
| Equal work and leaf return + | .336688 | .015312 | .138951 | .287016 |
| Equal work and leaf return − | .336688 | .014538 | .146763 | .284412 |

## A discriminating test for the area premise

Let $z=(1,-1,-1,1)$ and $u=(-7,-9,16,0)/16$. The first two pairs use $q\pm z/16$ and $q\pm u/16$. Both conserve mean work. The correlation $z$ preserves each marginal. The two affected edges lie in different subtrees. Each first detection or first joint echo from this leaf encounters at most one affected branch along its direct path and incident side contacts. The native checks confirm the cancellation on all fourteen receivers. The later leaf probability row $R$ at 13 satisfies $Rz=-0.141119032472\ldots$.

Choose $x=u-(Ru/Rz)z$. Then $Rx=Wx=0$ exactly and $\delta p=1$. The multiplier of $z$ lies between 1.81 and 1.82. The last pair uses $q\pm x/64$. Independent interval propagation bounds the 1118 terminal slope above 0.024 in the positive direction. The primary single frequency at that home changes by exactly $1/384$ between the pair. Thus a second measurement distinguishes the preparations at fixed mean work and leaf intensity. Any area depending only on those two means has zero slope on $x$. **If the transfer is volume matched**, its generalized entropy slope would still be $L>0$ for every gain.

The [spacetime paper](../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) gives the criterion in `par:capacity-stationarity-test` and `thm:record-stationarity`. The [Lean tests](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean) are `saturated_ceiling_on_fixed_volume_path`, `trace_volume_stationarity` and `blind_transfer`. This cell supplies the saturated information bound and the full normalized field tangent. For independently measured area and volume the remaining criterion is $\log d_i-\eta A_i=c+\lambda V_i$ on these words, or the same relation for gradients. At equal volume it requires no $B$ contrast and

$$
 \eta(A_{0b}-A_{1b'})=\log(4/3)
$$

for every choice of $b,b'$, within the sum of the two calibration errors. The implied slope is a contraction. A fixed tree or a fixed count of reports supplies no proper-volume measurement. Identifying the region with a proper ball, establishing this area calibration and identifying the modular stress on matched probes remain necessary for `thm:regional-einstein-bound`.

## Replay from RER

```sh
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.common.stationarity
folder=model/candidate_laws/reciprocal_seam_v5/research/holography/common/stationarity
python -B -W error -m "$pkg.ceiling"
python -B -W error -m pytest -q -p no:cacheprovider "$folder"
(cd Lean && lake env lean -DwarningAsError=true "../$folder/Ceiling.lean")
```
