# Can two charges move for zero field work when neither can move alone?

**[Can a relay pass every frequency test and lose the signal?](../private_transfer/README.md)** Yes. Copying which of 27 signals arrived can destroy a superposition. One extra test with a private reversal links all 27. With protected choices and sign averages accurate to one part in a trillion, the inferred chance of preserving any superposition exceeds 94.87%. The same receiver predicts 54 joint transfer rates. An alternative passes all 28 calibration inputs yet changes the results on the 26 reserved tests. All calibrated strengths agree. An intrinsic change with frequency remains open.

**Yes on two matched openings.** With both present a transfer at just one always changes the total field work. With both transfers the partners can agree on zero change in about 23% of all trials. Reversing one opening moves the deepest dip from line 7 to line 24.

Do the charges polarize each other? Observers can measure their signed interaction using fluctuations of the **whole** bill, including every failure. Those measurements predict the independently priced static interaction to within $10^{-10}$ and the dips on a held preparation. The calibrated power gain is one on all 26 lines. Ordinary radiation from the two writes accounts for the changing zero-work rate.

[Calculation](study.py) · [Receipts](result.json) · [Independent checks](test_scale.py) · [OW23](../../solutions/row_23.md)

## What the partners record

Use observer 0's complete Level 1 chart from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The [archive reader](../../row_04/equal_visit/acquire.py) checks the enrolled contacts. The openings and all detector readings are simulated follow-ups.

| Opening | Double to vacancy | Three colour holders | Initial stationary work alone |
|---|---|---|---:|
| A | 5 → 21 | 7, 23, 24 | .25112964 |
| B | 14 → 32 | 15, 29, 35 | .25109175 |

Use either separately, both together and both with B reversed. All unlisted holders have upper singles. Start at the stationary gradient, fixed zero magnetic centre and c5 vacuum or one quantum on one line. Sort lines by increasing work quantum $e_j=2\nu_j$, calibrated from [free propagation](../../row_04/quantum_flight/PROOF.md) and the [c5 work comparison](../../row_13/work_record/energy_reference/README.md). Incident frequency is the angle per paired record. The incident preparation, matching of counts and collective work reader are supplied.

Admit the [ordinary comparisons](../../../electric.py) at the same appointment with no intervening field step. These disjoint contacts are the only possible strict services. Each moves the lower charge of −3 thirds to the second holder with probability 1/2, independently, counting both collar values. All subsequent contacts are quiet. No exchange, mask, inverse or feedback acts. After 13 continuing local records under c2, c3 and c6, compare the holders' transfer bits with the field readers' total work change $B$ from the known input. A common free wait leaves these probabilities fixed.

Record the unconditional mean and second moment of $B$ and the fraction of **all attempts** in which both moved and $|B|<10^{-4}$. For an isolated opening count its one transfer instead. No outgoing frequency sorting or selection of successful trials enters the moments. Zero field work need not be zero apparatus or material work.

## Finding the openings before using any incident probe

Use outward incidence $D$, inverse $G$ of $DD^T$ on balanced charges and $W(q)=q^TGq/18$. These numbers are twice the ones in the [Level 202 mean balance](../../row_26/catalogue_source/opening/NOTE.md) for the same field. For endpoints $i,j$ put $d=\delta_i-\delta_j$, $x=Gd$, $R=d^Tx$, $v=x^Tq$. A sharp transfer changes stationary work by $(6v+9R)/18$. Its mean oscillating cost for each tested input is $(1-R)/2$, the squared circulation projection in the same units.

* Unchanged stationary work needs $v=-3R/2$. Twice the sum of $x$ at the tips must equal $3(x_i+x_j)$. Reversal preserves equality.
* Unchanged **mean whole** work needs $v=-3/2$ in the firing direction. This is the comparison made on the different Level 202 opening.

Exclude four bridges with $R=1$, which have no oscillating response. On the 101 others enumerate all $101\binom{78}{3}=7,683,676$ unlabelled tip layouts. Only A and B have equal stationary bills. None balances the mean in either direction. Exact integer lookup and independent repricing using a different ground give the same list. The three tips are the minimum to balance one double with at most +1 per compensator. The search gives no preference for these layouts at formation.

Now put them together. Let $X=3d_A$, $Y=3d_B$, $s=1$ forward and $s=-1$ with B reversed. Reprice the four charge words on these tips.

    I = Xᵀ G Y / 9 = 1774820838715220 / 1963796597440173183 ≈ .0009037701975.
    Stationary changes for 00, 10, 01, 11 = 0, −s I/2, −s I/2, 0.

Equal isolated prices alone would not force this. The [OW13 spectrum](../../row_13/radiation_exchange/PROOF.md) separates rational stationary changes from occupation changes. Here even finite resolution suffices. Bracket every positive work root to $2\times10^{-12}$ by opposite polynomial signs. By evenness and degree this accounts for every root. For vacuum or one incoming quantum the smallest nonzero radiation difference exceeds .00327511. Check every one-to-one and one-to-two difference. Three or more output quanta already cost at least $3e_1-e_{26}$ extra. A missing incident quantum costs at least $e_1$. Thus even allowing absolute bill error below $10^{-4}$, the window accepts only unchanged occupations with unchanged stationary price. It excludes both lone transfers in the paired preparation. In isolation move one tip 24 → 79 or 29 → 8. The stationary changes +.00041375 and −.00059713 remove the zero-work transfer altogether. This resolution argument does not extend to unbounded incoming energy.

## Predicting the joint rate from inclusive fluctuations

For a sharp history write $p_j=|a_j|^2$ for its [calibrated displacement](../free_response/README.md) power on each line. For a single transfer of three thirds on seam $l$, $p_j=u_j(l)^2/(2e_j)$ with $u_j$ the unit seam eigenvector on that line. Multiple writes add as amplitudes, with intervening free rotations if present.

Conjugating each number operator by the displacement adds $p_j+a_j b_j^*+\bar a_j b_j$ with $b_j$ the annihilation operator. On a number input $n$ the mean change is the stationary change plus $\sum e_jp_j$. The variance is $\sum e_j^2 p_j(1+2n_j)$. Distinct lines have zero cross expectation of the linear terms. The [unique history argument](../free_response/README.md) fixes sharp history weights independently of the incident line. For any such fixed ordinary schedule, subtracting the two unconditional second moments gives

    S(j) = (⟨B²⟩one j − ⟨B²⟩vacuum) / eⱼ² = 2 Σhistory P(history) pⱼ(history).

The branch-dependent stationary changes and all other radiation cancel. Let $a,b$ denote the two sharp displacements and $C_j=\Re(\bar a_j b_j)$. Then

    S_A = |a|²,    S_B = |b|²,    S_s = S_A + S_B + s C.
    C = (S_forward − S_reverse)/2,       I = −2 Σ eⱼ Cⱼ.

The last identity follows because the two distinct unit seam vectors are orthogonal. Their circulation inner product is the negative gradient inner product. The measured signed sum gives .000903770199. Dividing each measured $C_j$ by its independently calculated seam projection gives unity within $10^{-6}$, including the smallest absolute projection above $5\times10^{-6}$.

Hold back the **entire forward exposure**. Its double-transfer power is $p=3(S_A+S_B)-2S_{reverse}$. For that history the vacuum diagonal amplitude is $\exp(-\sum p/2)$. Moving one incident raising operator through the displacement multiplies the diagonal by $1-p_j$. The predicted joint rates are

    P(vacuum) = exp(−Σ p)/4,      P(one j) = P(vacuum) (1−pⱼ)².

| Joint zero-work rate | Vacuum | Line 7 | Line 19 | Line 24 |
|---|---:|---:|---:|---:|
| Forward | .233049 | .227631 | .233041 | .230631 |
| Reversed B | .232799 | .232799 | .228883 | .227503 |

All 27 held rates agree within $10^{-11}$ using rounded moment records. A second calculation exponentiates oscillator generators in 12 levels per line and checks the low-number matrix elements. This is an internal prediction between simulated observables. No blind external dataset or measured sampling precision is claimed.

## Control and limits

Multiply both sharp write powers by the same line-dependent gain while keeping the gradient unchanged. To preserve six standards, project the work vector off the six rounded vectors $p_A e^r,p_B e^r$ for $r=0,1,2$ and rescale its largest absolute component to 1/2 before adding one. Each isolated vacuum zero rate and both moments match within $2\times10^{-11}$. The paired noise instead infers gains from .650 to 1.500 and a putative static interaction .0133944, inconsistent with direct repricing. The unchanged-law forward prediction misses a rate by over .002. Receiver calibration must be independent. An uncalibrated frequency-dependent response could also bias these moments.

Like the [marked comparison](../../row_27/catalogue_link/material/launch/NOTE.md), this separates a sign change from a universal interaction change. The joint zero-work channel comes from comparing energy records. It does not force a simultaneous transition, energy conservation at every repair or induced polarization. Unrestricted transfer probabilities stay 1/2 and the joint probability 1/4. All incident quanta exceed the [first active stationary price](../dynamic_scale/README.md). There is no measured onset from that price. OW23 still needs a response beyond calibrated motion and field overlap with a separately predicted scale.

The [receipt](result.json) uses integers in units of $10^{-12}$ for moments, rates, gains and spectral values. Arrays of length 27 start with vacuum then lines 1 through 26. Rounding each second moment contributes at most $10^{-12}/e_j^2$ to each $S$. The resolution assumed for the binary event alone does not imply that precision for moments.

From the RER root omit `--mounted` to use the committed chart.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.dressed_scale
.venv/bin/python -B -W error -m "$m.study" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_scale"
~~~
