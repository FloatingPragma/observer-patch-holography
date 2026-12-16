# Three local directions from booked signs

[Booking rule](../../../SPEC.md#appointment-and-custody) · [Instrument](../../../detector.py) · [Counter](acquire.py) · [Probability inverse](orientation.py) · [Archived counts](counts.json) · [Certificate](results.json)

**2a · Observer measurements and effective fields.** On Level 10, three registered signed comparisons excite three independent components of the booked cell's slow band. This rank statement uses 7,035 pilot readings and 27,725 separate test readings, with conditional error probability below 1%. It requires no assumed detector directions. At the calibrated mean probabilities the same comparisons give the full Gram matrix of all twelve port directions. The conversion of a field contrast to a direction is a declared detector calibration.

**2b · Shared directions.** A raw and a corrected return can identify how neighbouring holders compare axes on a granted route. The two largest route classes give the same proper half turn on the three colour components. Their raw probes distinguish the two signed words. On a single grant each holder gets one setting and its copies. We pool identical settings across grants. The one-pass grants alone cannot synchronize all cells or identify a spatial metric.

## Which holders can compare?

Use [campaign 20261216-v5-r13952-02](../../../cloud/RESULTS.md), seed 2026120113 and sharp shot 0. The campaign digest is `444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b`. Level 1 manifest SHA-256 is `464bb991a20658c92f919cbe7994b8a3a74c897bb52b8b8f4645b283bd26accc`. Level 10 manifest SHA-256 is `f08c68dc0f6df2f934486bf2461edbc318283a85d58f12522b5bc876b05e7667`.

**1 · Substrate.** Require certified booking, continuously held original and both receiver records. Check bytes 2, 22, 47 of each row and reference 1 of the corresponding sharp visit record. Verify sibling exclusivity, the reciprocal slots, the physical mouths and the receiver's copy of both bits. Level 10 has 2,596,894 grants including 2,412,501 eligible originals. Chart classes 30 and 31 account for 1,827,154 and 582,755 of the originals. The two arms use separate matched preparations. The sharp label check certifies custody. No sharp label measurement is inserted into a detector run.

Examples on the mounted release, with slots and ports numbered from zero, are

| Level | Source → receiver | Slots | Physical ports | Word | Trial, blade | Raw, corrected |
|---|---|---|---|---:|---|---|
| 1 | 60 → 63 | 1 → 2 | 0 → 3 | 30 | 120, 5 | 0, 0 |
| 10 | 2406 → 2407 | 1 → 1 | 1 → 2 | 30 | 18, 7 | 1, 1 |
| 10 | 2191 → 2188 | 2 → 1 | 1 → 2 | 31 | 22, 5 | 1, 1 |

The [signed comparison](../../../../reciprocal_seam/SPEC.md#material-repair-and-booked-measurements) uses a held five-level code, reversible transfer, the receiver's port pulse and a binary analyzer on return. In the corrected arm the receiver undoes its chart after the pulse. Initial and final link sectors are unread. The three colour levels carry the same charge, so their off-diagonal readings survive. The last two weak blades are set to one half in the release reader. No extra analyser, launch, tunable duration or access to another holder's basis is requested.

## Probability inverse

For coordinate unit vectors $e_j$, write $B_j=-i[e_j]_\times$ on colour and zero on weak. In the [registered blade list](../../../../../../model/experiments/joined_seam/current_epoch.py) use indices $(13,7,5)$ and negate the middle contrast. A minus pulse is the admitted opposite setting, with the declared longer exposure. For a given arm let $D_p$ be the three differences of plus-outcome probabilities between the positive and negative port pulses.

**Proposition.** Let $v_p$ be the unit vector of the receiver's colour projector, $R$ the real proper colour turn of the chart, and $x_p=R^T v_p$. Then

$$x_p=\frac{25}{3+\sqrt 3} D_p^{\mathrm{corrected}},\qquad G_{pq}=x_p^Tx_q.$$

Indeed the [pulse table](../../../../reciprocal_seam/coupled/make_tables.py) uses $P_x=(I-xx^T-i[x]_\times)/2$ and a weak rank-one projector $Q$. For a returned unitary $M$ the excess over one half on $B$ is $\operatorname{Im}(\overline{\operatorname{tr}M}\operatorname{tr}(BM))/25$. The corrected pulse has trace $3+2\cos\theta$ and $\operatorname{tr}(B_jP_x)=x_j$. Take the signed difference with $\theta=\pi/6$. The formula uses only measured probability differences after calibration. The actual clock instrument launches and reads at port zero. It does not supply a scan over twelve separate clock positions.

Let $A$ be the booked adjacency. With $O$ the opposite permutation and $A_2$ distance-two adjacency, define $X=5(I-O)$ and $Y=A-A_2$. From the [v5 cell identities](../../../SPEC.md#cell),

$$
P_s=(X+\sqrt 5\,Y)/20,\qquad P_s^2=P_s,\qquad
\operatorname{tr}P_s=3,\qquad (5I-A)P_s/2=\lambda P_s,
\quad\lambda=(5-\sqrt5)/2.
$$

The [booked hand](../../../../reciprocal_seam_v4/booked_hand.py) and [Gram theorem](../../../../../../Lean/Screen/PortGramRepairBand.lean#L214) identify this band. The pulse construction uses the oriented slow eigenframe for colour. At its exact calibrated probabilities $G=4P_s$. Indeed each unit row of the orientation frame comes from an equal-norm tight basis of this eigenspace and $R$ preserves dots. Thus a pair has inner product $1, 1/\sqrt5,-1/\sqrt5,-1$ at graph distances $0,1,2,3$. Ports 0, 1 and 4 have Gram determinant $(2+2/\sqrt5)/5>0$. Every Euclidean realization needs at least three directions, and these readings fix the complete local frame up to a common orthogonal transformation. The identity checks all 120 corrected code calibrations. It assumes the specified analyzer and pulse model. The next check asks whether the archived bit counts actually resolve the three components.

## A counting certificate independent of the calibrated directions

Use only word class 30, signed single-port trials and the three corrected analyzers. Assume independent Bernoulli signs given the booked settings and a common conditional mean per setting within the cohort. The probability statement is conditional on this sampling model. A fixed pseudorandom replay alone does not prove independence.

Select pilot families whose identifier $\lfloor i/4\rfloor$ is divisible by five. Take the orthogonal polar factor of their empirical $12\times3$ contrast matrix, rounded to $10^{-4}$, and call it $W$. Neither the ideal frame nor the chart permutation enters that selection. Write $\widehat D$ for the same signed differences on the remaining families. Each of the 72 signed bins has at least 336 trials. In [readings.py](readings.py) rational principal minors certify

$$
 W^TW<1.001 I,\qquad
 \widehat S=(W^TP_s\widehat D+\widehat D^TP_s W)/4>0.126 I.
$$

The check first gives $0.127 I$ using $2.236068$ in place of $\sqrt5$. Since $\|Y\|\le10$ the projector error is below $5\cdot10^{-7}$, and $\|\widehat D\|\le6$.

For a fixed unit $v$, the quadratic form of $\widehat S-S$ is a sum of centered Bernoulli variables with squared coefficient sum at most $1.001/672$, by $\|P_sWv\|^2\le1.001$. Use the 342 nonzero integer triples in $[-3,3]^3$, normalized. Rounding three times an extremal unit eigenvector gives an angle with sine squared at most $1/12$. The quadratic form in that direction has magnitude at least $5/6$ of the spectral norm. Hoeffding and a union bound give

$$
\Pr(\|\widehat S-S\|>.110)\le684\exp[-2(.110\cdot5/6)^2/(1.001/672)]<.01 .
$$

Hence $S>0.016 I$ at this confidence, so $P_sD$ has rank three. Every slow direction has a detectable contracted response. This does not force vanishing leakage outside that band or certify each exact Gram entry from finite counts.

## Recovering the neighbour turn

First restrict the possible colour chart to a half turn $R=2aa^T-I$ with a traceless unitary weak block in $SU(2)$. No axis or permutation is supplied to [decode](orientation.py). Each raw contrast, paired with the corrected one, gives

$$m_p=25 x_p^T D_p^{\rm raw}=(a^Tx_p)^2.$$

To see this use $B(x)=-i[x]_\times$, $B(x)P_x=P_x$ and $P_{Rx}R=RP_x$. Thus $\operatorname{tr}B(x)R=0$ and $r=\operatorname{tr}(B(x)P_{Rx}R)=\operatorname{tr}(P_xR)=-(a^Tx)^2$. The trace of the raw unitary is $-1+z r+\bar z q$, with $z=e^{\pm i\theta}-1$ and $q$ purely imaginary since the weak chart is traceless. In the signed difference the $q$ term cancels and $-2r\sin\theta=-r$ remains.

The six unoriented lines have $M_j=x_jx_j^T$, $\sum_j M_j=2I$ and off-diagonal overlaps $1/5$. Therefore five raw projections suffice. Use ports 0, 1, 4, 5, 8 here. Infer the sixth $m$ from $\sum_j m_j=2$, then

$$aa^T=\tfrac54\sum_j m_jM_j-\tfrac12 I.$$

The other seven raw projections check the result. All 30 registered signed half-turn words pass the probability inverse. For classes 30 and 31 the induced colour permutation is $(0\ 3)(1\ 2)(4\ 5)(6\ 7)(8\ 10)(9\ 11)$. The observed physical mouths on Level 10 use only the three pairs $0\leftrightarrow3,1\leftrightarrow2,8\leftrightarrow10$. The remaining directions are tested by the receiver pulse menu. Relating the permutation to private port names assumes the common port-to-pulse calibration. The two directions of the signed word have identical corrected colour responses and different raw returns.

## Reserved readings and clock

* **Chart selection.** In each cohort separately, compare the signed bits with all 120 registered pulse tables. The grouping is supplied by the word byte. The decoder receives the counts and looks up all candidates without the byte. Corrected imaginary settings leave exactly 30 and 31 on both cohorts. The raw returns over all settings select 30 on the first and 31 on the second. This distinguishes the signed transport within the specified menu. No such choice is possible from the corrected colour contrasts alone.
* **New analyzer settings.** Reserve five real colour blades on the single pulses and three imaginary blades on the 132 ordered pulse pairs. Their independent corrected comparisons again select exactly the two reciprocal words. The held sample sizes are 76,757 real and 253,554 ordered readings. The probability inverse predicts all of them from the inferred vectors with the registered conjugate weak trace. For real traceless $B$ use $\operatorname{tr}(BP_x)=-x^TBx/2$. In order $x$ then $y$, the imaginary blades see $\operatorname{tr}(B_jP_yP_x)=(1+x\cdot y)(x+y+i x\times y)_j/4$. Reversing order flips the cross term.
* **Order control.** For the two corrected order predictions $p,q$ compare $T=\sum(p-q)[k-n(p+q)/2]$ over both cohorts. The expectations are $+14.4801$ and $-14.4801$. The measured score is $14.8200$. A two-sided Hoeffding width of $10.4911$ at risk .001 accepts only the registered order.
* **Hand control.** The booked clock records two quadratures on matched copies at exposure counts $96,97,98,107,180,181,182,191$. Compare $1/6+(\cos,\sin)(\lambda n\pi/6)/(4\sqrt3)$ componentwise. All sixteen readings agree with the slow gap at simultaneous risk .001 and every exposure rules out the conjugate fast gap $(5+\sqrt5)/2$. At 98 exposures the larger absolute discrepancy is .000166 versus .183024 for the fast choice, at allowance .001600. The pulse unit and quadrature rule are supplied. Adding twelve to the gap is invisible at these settings. A clock exposure is not a universal elapsed time.

For the chart test use the loss $L_p=\sum(np^2-2kp)$ on setting counts $n$ and plus counts $k$. Against the best candidate $q$, set $D^2=\sum n(p-q)^2$. Reject $p$ if $L_p-L_q+D^2>\sqrt{2D^2\log(120000)}$, allowing $10^{-6}$ numerical slack. If $p$ is the conditional truth, each individual comparison has the one-sided Hoeffding bound and a union over the 120 opponents costs at most .001. The eight chart tests, order and hand controls and rank bound cost at most .02 in total by a union bound. This assumes membership in the candidate menu for interpreting the selected chart. It is a test of the two named cohorts, with no claim about arbitrary preparations or unmatched apparatus.

**Global ambiguity.** Each four-sibling family grants at most one comparison. The graph of these booked returns is a matching. Rotating every local frame within one connected component together leaves all of its dots, transfer comparisons and clock readings invariant. A different component can rotate independently. A physical cross-family identification requires a connecting comparison that transports a calibrated frame, or two non-collinear directed probes with a handedness rule. The primary load and charge records supply neither operation. These readings support an operational three-direction comparison at a booked neighbour. They leave the 3D positions of the holders open.

## Reproduction

From the research repository root, run the counts and certificate with Python 3.11 or later and NumPy. The last test uses the mounted campaign, including Level 10. Without the mount the retained counts suffice for the first four tests.

```sh
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.band
python -B -m "$pkg.readings" --check
python -B -m "$pkg.acquire" "$observations" --check
OPH_V5_OBSERVATIONS="$observations" python -B -m pytest -q -W error \
  -p no:cacheprovider -o consider_namespace_packages=true \
  model/candidate_laws/reciprocal_seam_v5/research/holography/band
```
