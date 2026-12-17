# Can both observers predict the log ratio from eligibility?

**2a · Sharp measurements.** On each mutually enrolled comparison, use the incoming loads and charges to decide whether electric transfer is possible. Keep both endpoints' sharp outputs. Test whether the two possible electrical answers occur equally often **when possible**. The resulting log ratio estimates the residual in [`Gate.defect`](../Gate.lean). This measures a conditional information term on the specified sharp detector copies. It does not calibrate proper area.

[Signed-record census](scan.json) · [Intervals and controls](balance.json) · [Streaming reader](scan.py) · [Two-end check](both.py) · [Analysis](balance.py) · [Tests](test_balance.py)

## What the observers compare

v5 job `20261216-v5-r13952-02`, release `20261216-recorded-seam-v5`, shot 0, [campaign](../../../../../cloud/receipts/campaign.json) SHA-256 `444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b`. Use Levels 1–4, 8 and 10 with seed 2026120113 and the Level 202 radius-13952 internal core with seed 2026120202. The [run digests](scan.json) are checked against the local release and mounted mirror. Stream every reported contact file. Verify byte lengths, SHA-256, the two labels before and after at the pair, the first charge change against its signed flux, the opposite endpoint change, the visit class, and the total electric price. The Level 202 count includes contacts with both ends in the reporting core. Crossings and the halo outside the core are excluded from the statistic. Abstentions have no paired reading. No residual-settlement filter enters.

Each census row is `[class, A_in, B_in, A_out, B_out, E_A, count_depth_1_to_4, count_depth_above_4]`. The [declared instrument](../../../../../SPEC.md#primary) maps sharp labels `0…6` to loads `0,1,1,1,1,1,2` and signed charges `0,1,1,1,0,−3,−3` in thirds. The contact stores one signed field and both label changes. On Levels 1–4 also read each owner's separate electric, visit and incoming-load records through the verified neighbour and reciprocal-slot arrays. Compare each second sign directly. The observation concerns one primary write on the two observers' local lists. The sealed priority and dependency rank supply an order for the proof. Neither supplies elapsed time.

Let $R$ mean a strict pair or an odd load gap with different incoming charges. Let $J=\mathbf1[E_A\ne0]$. With incoming stock labels $a,b$ and outgoing $x,y$, $E_A=Q(x)-Q(a)=Q(b)-Q(y)$. On strict inputs exactly one of the two equally probable weak orientations gives a transfer. On enabled odd inputs only exchange does. All other cases give zero. This uses sharp copies with the entering charges available. A load comparison alone cannot always decide eligibility.

Write $M$ for all active pairs, $n$ for those enabled, $s$ for enabled transfers. The empirical log weights are $a_j=-\log\Pr(R\mid J=j)$ with $a_1=0$. Moving probability from 0 to 1 gives

$$
 H'=\log\frac{M-s}{s},\qquad
 a_0=\log\frac{M-s}{n-s},\qquad
 H'+a_1-a_0=\log\frac{n-s}{s}.
$$

The additional forecast $a_0^*=\log((2M-n)/n)$ uses only the incoming eligibility test. Later inputs can depend on previous outputs. It avoids using the **current** outcome to classify an exposure.

## Why the sample size is allowed to change

Three homes with labels $(0,1,0)$ meet in order AB, BC. A transfer at AB leaves BC empty. Exactly one eligible contact then means the first answer was yes. On the other branch there are two eligible contacts. The tested probabilities of $(n,s)=(1,1),(2,0),(2,1)$ are $1/2,1/4,1/4$. A binomial law conditional on the final count would be wrong.

For each test use a predictable indicator $I_t$ in the actual sealed order, including other contacts in the preceding history. Eligibility, labels, orientation, core membership and the two depth bands are known just before the draw. The archive groups records by outcome. Only full totals are used from this grouping. In the ideal fresh-draw model put $n=\sum I_t$, $S=\sum I_t(2J_t-1)$ and let $m_t$ be that sign's conditional mean when selected. For each fixed real $\lambda$, Hoeffding's bound makes

$$
 \exp\left(\lambda[S-\sum I_t m_t]-\lambda^2 n/2\right)
$$

a nonnegative supermartingale. Integrate over $\lambda\sim N(0,1/\rho)$ with $\rho=\max(1,\text{reporting owners}/64)$. Completing the square and applying Ville's inequality gives a simultaneous bound over stopping times,

$$
 |S-\sum I_t m_t|\le w(n),\qquad
 w(n)=\sqrt{(\rho+n)\big[2\log(1/\alpha)+\log(1+n/\rho)\big]} .
$$

Use $\alpha=0.01/(7\cdot32)$ per test, at most 32 per run. No cross-run independence is required. The rate interval covers the exposure-weighted mean conditional probability, clipped to $[0,1]$. Under fair transfer $m_t=0$, so the absolute log residual is at most $\log((n+w)/(n-w))$ when $w<n$. A null field in the JSON denotes an undefined log or an unbounded tolerance. The actual release uses deterministic addressed draws. These uncertainty statements assess compatibility with the ideal conditional probabilities. They do not prove randomness of a fixed seed.

## Results

All seven broad estimates and 166 nonempty secondary selections agree with the fair model within the specified bands. The secondary selections split strict and odd, depth 1–4 and higher, direction of incoming charge contrast, and the 18 enabled ordered label pairs. These overlap. Two label selections have no exposure on Level 1. All log quantities are in nats.

| Level | Active | Eligible zero | Transfer | Log residual | Fair tolerance |
|---|---:|---:|---:|---:|---:|
| 1 | 105 | 13 | 12 | +0.080043 | 4.853679 |
| 2 | 411 | 58 | 72 | −0.216223 | 0.923954 |
| 3 | 1,671 | 240 | 274 | −0.132489 | 0.441218 |
| 4 | 6,789 | 1,032 | 1,104 | −0.067441 | 0.213824 |
| 8 | 1,727,513 | 279,397 | 278,737 | +0.002365 | 0.013179 |
| 10 | 27,648,762 | 4,467,484 | 4,466,687 | +0.000178 | 0.003294 |
| 202 core | 384,942,354 | 62,201,649 | 62,204,405 | −0.00004431 | 0.00088270 |

On the Level 202 core the incoming prediction is 1.64644130, the empirical $a_0$ is 1.64645918 and the entropy derivative is 1.64641487. The time-uniform interval for the mean eligible transfer probability is [0.49979040, 0.50023175]. Strict contacts account for 5,889,699 of the transfers and enabled odd contacts for 56,314,706.

**Load-only control.** Treat every unequal load as eligible. This rejects equal electric outcomes on Levels 4, 8, 10 and 202. On Level 202 the wrong log residual is 0.39837817 against a tolerance of 0.00079199. There are 30,446,038 equal-charge odd encounters. They include 15,223,478 actual label exchanges, with zero transferred charge in every case. Comparing vacancy 0 against either 1 or 4 gives identical incoming loads and identical first-end charge. Only 1 enables transfer.

**Changing the preparation.** The depth 1–4 and higher-depth Level 202 groups give log residuals +0.00016046 and −0.00007639 when calibrated locally. Their measured $a_0$ values are 1.54153334 and 1.66194707. Transferring the former unchanged to the latter leaves 0.12033733 nats. Fairness alone does not select one common area scale.

More generally let $q=\Pr(J=1)=\Pr(R)/2$ at the fair reference. Holding the two measured conditional log weights fixed, $H(p)+(1-p)a_0$ is stationary at $p=q$ for $a_0=\log((1-q)/q)$. A different experiment varies the opening and recomputes $a_0(q)$ from each new fair cohort. Then $H(q)+(1-q)a_0(q)=-\log q$ has derivative $-1/q$. This distinguishes fixed calibration from changing the aperture during the transfer. The remaining physical question is whether an independently calibrated proper area at matched volume has the required slope on that same operational variation.

## Replay from RER

The compact analysis and tests use repository files. For a fresh raw scan, point `observations` to the archived campaign root containing all seven manifest directories. The small-sphere electrical check uses the same root.

```sh
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.common.loggate.archives
folder=model/candidate_laws/reciprocal_seam_v5/research/holography/common/loggate/archives
python -B -W error -m "$pkg.balance"
python -B -W error -m pytest -q -p no:cacheprovider "$folder"
python -B -W error -m "$pkg.scan" "$observations"
python -B -W error -m "$pkg.both" "$observations"
```
