# One station can predict the colour field on 15 sites

**2a · Receiver experiment.** Observer 0 at 1118 and the leaf at 1104 each used only local colour counts from matched preparations. Each predicted **420 of 420** withheld terminal probabilities across all 15 stations of two release trees, including the response to an additional question asked at 1119. The two readers share the guide calibration. Neither receives the other's counts, interior observations or preparation labels. The release calculation and counts are simulated follow-ups on the v5 registration.

[Single-station plan](SOLO.md) · [Counts](solo_opening.json) · [Frozen forecast](solo_forecast.json) · [Held readings](solo_held.json) · [Results](solo_results.json) · [Exact ranks](ranks.json)

## What the stations do

Use [the echo panel](../../cycle/README.md), campaign `20261216-v5-r13952-02`, Level 202 manifest `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Add 1,597,150,000 to each address. The complete connected panel has 16 enrolled links. Order their tuples (depth, lower address, upper address). Admit a link if it joins two different components, scanning forward for the early tree and backward for the late tree. Release **both** in ascending tuple order under the [registered finite-tree law](../../../../SPEC.md#release-and-detection).

* The early tree omits 790–796 and 1114–1117. One return takes six matched layers.
* The late tree omits 1113–1115 and 1113–1118. One return takes five matched layers.

Both contain all 15 stations. Their union covers all contacts. Each copy releases on one tree only. One return is one complete repetition at that station, including scheduled waits. The direction and order specify the contacts in this instrument. The clock does not equate six writes on one setting with five on another in proper time.

Place one label 2 among fourteen labels 1, with fixed exterior and zero internal flux. Allow mixtures and coherent combinations of locations. On each tree [check.py](check.py) verifies all 15 basis inputs against v5 primary. All loads are one and all charges are equal. The reports and private tape are identical across positions. Links remain zero, so the isolated label contrast adds coherently. No unread location mark is inserted by this primary. A charge detector alone is blind here. Supply a label-selective colour reading. For one optional comparison record whether the tag is here **before** release and ignore the answer. On separate copies measure that same local question only after a chosen number of complete returns.

The [mirror phase experiment](../../mirror/PHASE.md) identifies the exchange block in its specified neutral setting up to conventions. Here the equal-charge colour restriction of the law gives the same one-tag amplitudes $a=(1-i)/2$ to stay and $b=(1+i)/2$ to exchange. The sector calculation checks the restriction directly. No two-colour interaction phase is inferred from that earlier neutral experiment.

## Why these local reports suffice

For a colour question at site $b$ let $P_b$ be its rank-one effect. At return $n$ the yes effect is $E_{bn}=U^{-n}P_bU^n$. Asking at the opening and ignoring the answer replaces it by
$$
 \mathcal D_b(E)=P_b E P_b+(I-P_b)E(I-P_b).
$$
This comparison uses fresh preparations. It never treats a question as a passive reading of an uninterrupted path. A real linear combination of these effects and the known normalization gives the same combination of mean detector readings. Full rank 225 spans every Hermitian comparison on the 15-dimensional input, including predictions for joint or sequential instruments whose dynamics and effects are specified.

**One receiver.** The [integer checks](probe.py) prove these ranks independently at 1118 and at 1104, including normalization.

| Menu | Rank |
|---|---:|
| Either tree separately, every unmarked return at that receiver | 212 |
| Same tree, 0–195 unmarked and 1–28 with the opening question | 225 |
| Both trees, returns 0–111 with the common opening counted once | 224 |
| Previous line plus the early tree with one opening question and a return at 1 for 1118 or 2 for 1104 | 225 |

Each complete menu has 224 binary probabilities. This is minimal for arbitrary preparations because the interior of the normalized Hermitian domain has 224 real dimensions. On one fixed tree with only the optional opening question, marked rows add at most 28 dimensions regardless of stopping times. The difference has support only in the 14 complex off-diagonal entries incident at $b$. Hence the maximum stop must reach 195 in that class. With two trees, the common zero and just one extra marked setting require reaching 111. The shortest single-tree inverse is numerically ill-conditioned. We use longer two-tree banks for finite noise.

**Which phase is missing?** The uniform coherent preparation $u=(1,\dots,1)/\sqrt{15}$ and the uniform incoherent mixture give the same $1/15$ occupation after every unmarked exchange sequence. Every swap fixes $u$ and every unitary preserves the uniform mixture. Their difference spans the entire invisible direction of the rank-224 menu. Hence even that menu predicts all unmarked occupations under any of these specified exchanges. With an opening question at $b$, the coherent probability becomes
$$
 [1-2\operatorname{Re} z+2|z|^2]/15,\qquad z=(U^n)_{bb}.
$$
The mixture stays at $1/15$. On the early tree, $z=(-1-i)/4$ at 1118 after one return, giving $7/60$. At 1104 the first return gives $1/15$ for both, so it cannot close the gap. The second has $z=1/4-i/2$ and gives $3/40$ for the coherent opening. This is the additional physical comparison.

**C and the leaves.** On either tree this boundary has sharp rank 216 over all unmarked returns. The two boundaries together reach 224 in just 16 stops including zero. A single additional marked return at C gives 225. If a coherent phase reference is supplied, the complex linear rows of the boundary at 0, 1 and 2 span all 15 wave components. Indeed four separate preparations $(u+s x)/\sqrt2$, $s=1,i,-1,-i$, with a unit contrast $x\perp u$ give $(U^n x)_b=\sqrt{15}(p_1-p_{-1}-i(p_i-p_{-i}))/2$. The sharp reconstructions do not require those four quadratures. No protocol here distinguishes simultaneous complex conjugation of the entire calibration and all preparations, or measures absolute phase.

**Certificates.** All gates are dyadic Gaussian rationals. Reduce coefficients modulo 65537 with $i=256$, using $-256$ for the conjugate. A nonzero minor gives a lower bound in characteristic zero. The sharp rows flatten the Hermitian effects, whose real rank equals their complex rank by taking adjoints. The single-station complex rows through 14 have rank 15, so each unitary has 15 distinct eigenvalues by the spectral theorem. The stationary Hermitian part therefore has dimension 15 and is spanned over the reals by the Hermitian and skew-Hermitian parts of powers 0 through 14, dividing the latter by $i$. Its real observation rank, including the trace, is at most two for a single counter and exactly six for each boundary. The latter is checked on integer numerators after clearing powers of two. Adding the remaining 210 dimensions proves the all-time ceilings 212 and 216. No numerical cutoff decides a rank.

## Two held comparisons

[First plan](PLAN.md) · [Training](opening.json) · [Forecast](forecast.json) · [Held](held.json) · [Report](results.json)

1. The boundary readers used 0–31 on each tree and one opening question at C. They predicted all **532** unseen probabilities. Maximum error was $7.996\times10^{-6}$. Moving the detector assignment one place missed 405 of 525. Dropping the question at return 3 missed 180 of 210. The extra check was a single isolated exchange between C and 1119. For local probabilities $p_C,p_{1119}$ at release the contrast $p_C+p_{1119}-2p'_C$ was inferred as $0.999999594$ and $-0.999996024$ for opposite openings, allowance $0.000020839$. The reserved terminal readings at C were zero and one. This operational sign is relative to the chosen exchange, with no conversion to a velocity.
2. [Each observer separately](solo.py) then used new counts for returns 0–127 on both trees plus its own extra question. On seven preparations they each predicted both trees' 15 probabilities at return 157 and at return 197 after one unanswered question at 1119 at return 5. Both readers were checked against the same 420 withheld counts. Maximum absolute errors were $0.000040661$ for C and $0.000043909$ for 1104. Swapping trees missed 329 and 330 respectively. These two tests share their held bank.

The seven preparations cover two localized openings, the uniform coherent and incoherent alternatives, two opposite relative phases at C and 1119, and a complex mixture. They are supplied on repeatable copies, with the same preparation across tree changes. The forecasts were saved before the corresponding held samples. The controls use the same declared calibrations. The first reader uses [calibrated rows](menu.py) and [observed frequencies](reader.py). The second propagates all held questions linearly as well.

**Uncertainty.** On each binary setting draw $M=2^{36}$ independent simulated copies. Represent Hermitian effects by their diagonals and $\sqrt2$ times real and imaginary upper entries. If $A$ is the measured menu augmented by normalization, a target row $B$ has weights $BA^+$. For the coefficients $w$ excluding normalization, use
$$
 \delta=\sqrt{\log(2\cdot8192/.001)/(2M)}.
$$
The first test uses $\delta(1+\|w\|_2)$ for prediction versus the withheld frequency. The second uses $\delta\sqrt{1+\|w\|_2^2}$. Both include $10^{-7}$ numerical margin. Weighted Hoeffding and a union bound cover each bank separately at risk .001 under independent repeat trials and the calibrated law. Rounding, pseudorandom generation and floating-point inversion are replayed, without a formal interval proof for systematics.

**2b · Scope.** The stations agree about the named receiver outcomes. The [echo ruler](../../cycle/README.md) uses isolated paths with a charge change and a different timing instrument. No proper duration, rotational continuum, propagating electric field, gravitational effect or free evolution on a graph with cycles is inferred.

## Reproduction

From the research repository root use Python with NumPy, NetworkX, SciPy, python-flint and pytest. The tests replay every draw from its recorded seed and every inverse. The two source banks were generated using the Collider binary multinomial sampler in `science/paired_space/beacon_calibration.py`, SHA-256 `4af8f59a55406d36eae48c4fe773304513e360469f9a1bdc1bf81a4aa5609bbf`. The [portable replay](counts.py) includes the same two-category sampling rule. No external working tree is needed for verification.

```sh
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.common.field
python -B -m "$pkg.probe" --check
python -B -m "$pkg.reader" results --check
python -B -m "$pkg.solo" results --check
python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true \
  model/candidate_laws/reciprocal_seam_v5/research/holography/common/field
```
