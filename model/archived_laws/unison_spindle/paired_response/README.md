# Can an observer distinguish a field impulse from a meter offset?

**Yes in this experiment.** On twelve matched level 2 preparations a field impulse and a meter offset gave the same first report. Receivers could identify which one had occurred from the next opening. The first two allocation histories agreed. At the third visit 67 contacts changed allocation with the same incoming loads. A calculation using matched noise predicted every changed contact, including 187 further changes in the entering loads.

[Plan](PLAN.md) · [Changed instrument](apparatus.py) · [Quiet readings](read.py) · [Returns](returns.py) · [Challenge](challenge.py) · [Hand comparison](phase.py) · [Spindle receipts](spindle.jsonl) · [Loom receipts](../../unison_loom/paired_transport/loom.jsonl)

The primary experiment changes how Unison Spindle uses reports. Repeat it with the Loom hand as a control. The separate [native Spindle](NATIVE.md) and [native Loom](../../unison_loom/paired_transport/README.md) experiments keep the original laws. Both native laws leave the next allocation independent of the field. The final law remains open.

The [boundary experiment](BOUNDARY.md) uses 72 more settlements. The paired controller responds to both meters across whole regions. With the next opening difference the receivers can also tell whether the controller retained the previous transfer.

The [work experiment](WORK.md) derives an alternative decision from the cost of the same unit that drives the field. It needs only the two current opening reports. On 88 fresh settlements observers can measure the effect in both directions. The original laws keep their fair allocation.

The [first use experiment](first_use/README.md) lets a single use that decision once. A proof bounds the time to settlement in passes. On a new panel the earlier records predicted 1,683.02 exchanges and the receivers counted 1,683 with both current readings hidden during prediction.

The [reaction experiment](reaction/README.md) lets two witnesses restore the pair they lost at their previous meeting. On 48 more settlements a calibration from ordinary moves and losses predicts returns on larger spheres. An inserted price is visible. The unpriced records remain compatible with zero.

## 1 · Substrate

**Which transfers actually survive?** At a meeting of a vacancy and a double, both become singles. Every other contact preserves each population in the pair. Across the original eight bookings of Spindle the two ends of the contacts give the following transition counts. Loom repeats the same loads.

| Incoming load | To zero | To one | To two |
|---|---:|---:|---:|
| Zero | 3,478 | 3,392 | 0 |
| One | 3,179 | 341,572 | 3,128 |
| Two | 0 | 3,341 | 3,350 |

The difference is exactly 213 strict repairs, counted independently by matching the two ends and by subtracting the first and last populations. A rule preserving all three populations cannot implement these full histories. Use receivers 0 and 79 on level 1 and 0 and 319 on level 2 at the [Spindle](../manifest.json) and [Loom](../../unison_loom/manifest.json) bookings. The [archive reader](read.py) checks both manifest digests against [the reference hashes](../trial_booking.py).

### Use a second measurement of the same closing impulse

For a seam oriented by increasing home label let $O=(lo+hi)/2$ be the opening mean, $Z=(lo-hi)/2$ its contrast, $C$ the closing meter and $f$ the lower home's gain. Use the two incident loop reports $z=(2\,\mathrm{Im\,tr}_3-3\,\mathrm{Im\,tr}_2)/5$ with the signed coefficients $B$ of the [central balance](../../unison_loom/BALANCE.md). Each coefficient is the traversal sign times two divided by the ring length. Each home already receives those two corner readings. Form
$$
X=O+f-Bz,\qquad v=3\left(1+\tfrac{13}{25}\sum_a B_a^2\right).
$$
Here $B$ denotes the row of this seam. Under the supplied Gaussian meters, $X$ and $C$ read the same closing component with independent errors of variances $v$ and 3. This follows by projecting the field update onto the central generator. The term $13/25$ sums the squares of the two loop coefficients. Conditioning may include the opening difference and resulting transfers since the fresh mean noise is independent of the difference. It must exclude subsequent decisions. The two errors on one seam are independent. Adjacent seams share loop noise. The deliberate first disturbance below is an exception to the common mean.

**What response did we choose?** Ask which of two unit shifts $j=\pm1$ better explains the pair, with equal reference weights. The cost is $(X-j)^2/(2v)+(C-j)^2/6$. Minimising relative entropy to the fair reference plus mean cost gives weights proportional to the exponential of minus the cost. Subtract the minimum to obtain relative entropy to these weights. Their mean is
$$
b=\tanh(C/3+X/v).
$$
A redistribution of the two reports preserving their precision-weighted sum leaves this response invariant. This is a declared two-point calibration. The field can take other values. Deriving these two alternatives and the full A3 objective on overlapping patches remains open.

On the next visit subtract $b$ from the lower opening and add it to the upper one. This preserves $O$ and shifts $Z$ by $-b$. Both the winner and the port rotation use this new contrast. The first visit is unchanged. Every odd winner has conditional probability at least $\Phi(-1/\sqrt3)$ since $|b|\le1$. The [bounded-path settlement argument](../electric_response/README.md) therefore applies. Across disjoint schedules the bias uses only the preceding committed readings. The new apparatus still supplies the initialisation, Gaussian meters, gain convention, link rule, hand, reset and quantum sign probabilities.

## 2a · Quiet trials

Use the [eight specified preparations](PLAN.md), both hands, and three rules. No pulse. Read every odd contact after the first write. A spare unit goes to the lower address with probability $\Phi(-b/\sqrt3)$. A vacancy moves in the direction opposite to the unit, a double in the same direction. Score the next winner before using either of the new opening reports. The one-meter comparison uses $\tanh(C/3)$ and the [earlier feedback experiment](../electric_response/README.md) uses $\mathrm{sign}(C)$.

| Rule run | Mark | Trials | Moves | Against fair | Against sign | Against one meter | Against pair |
|---|---|---:|---:|---:|---:|---:|---:|
| Native | Vacancy | 6,099 | 3,002 | — | 599.50 | 151.35 | 248.07 |
| Native | Double | 5,941 | 2,943 | — | 672.61 | 155.69 | 243.69 |
| Sign | Vacancy | 5,761 | 2,992 | 611.85 | — | 251.66 | 364.46 |
| Sign | Double | 5,226 | 2,694 | 492.03 | — | 190.75 | 286.93 |
| Pair | Vacancy | 8,041 | 4,126 | 284.66 | 515.87 | 130.59 | — |
| Pair | Double | 5,475 | 2,858 | 216.48 | 318.93 | 91.56 | — |

The final four columns are natural log likelihood ratios. The earlier packet and the current incoming loads are known before revealing each fresh contrast. Under each fixed rival the likelihood ratio is a nonnegative martingale, so a stopped log ratio above $\log(1000)$ has nominal risk at most 0.001 per test. The 18 comparisons have union bound 0.018 under the instrument assumptions. The two hands share the same draws and allocation histories. Count the evidence once. These trials test whether the delivered data recover a deliberately installed response.

**Does a moving mark contribute to an independent reading?** Select an odd swap followed by the same two homes meeting again, with no transfer or like-mark meeting at either end between contacts. The [held-out opening estimate](NATIVE.md#2a--two-readings-on-the-same-crossings) on the paired trials gives 1.025 [0.632, 1.417] on 927 vacancy returns and 0.980 [0.498, 1.462] on 603 double returns. The respective numbers of holds were 387 and 249 against summed predicted probabilities 404.0 and 258.2. These exploratory estimates motivated a further comparison.

**Does the explicit $f$ in $X$ matter?** Keep every other input, omit just that term and predict the next winner. Quiet log ratios were 7.03 and 3.95. On fresh returns starting with visit three or later in the challenge, the field arm gave 2.66 and 6.89, the offset arm 3.52 and 4.15. All four fresh comparisons stay below the specified threshold. Keep these competing controllers tied on this test. Removing a unit from both readings instead changes a different hypothesis.

## 2b · A field impulse or just a meter offset?

Use seeds $241002+1000k$, $0\le k<12$, level 2 and receivers 0 and 319. Both arms use the paired rule. Supply the alternating signed circulation $J$ from the [corner experiment](../electric_response/apparatus.py), adding no net load. One arm adds $JY$ to the field after the first drift. The other adds $J$ to the first closing meter before either endpoint records it. There are no later interventions. The field impulse costs work. The comparison supplies no work reservoir or universal energy scale.

**One delivered history.** The first reports agree in the matched calculation. At visit two the difference $O_2-C_1$ has mean zero for the field arm and $-J$ for the offset. Its covariance is $6I$. The difference cancels the undisturbed field exactly. The new opening mean is independent of the controller's previous shift. Thus the log likelihood ratio from the difference alone is
$$
J^\top(O_2-C_1+J/2)/6 .
$$
Without using the source label, the 12 field scores ranged from 50.78 to 92.22 and the 12 offset scores from −81.22 to −39.78. Each crossed the correct signed threshold. The 24 decisions have union bound 0.024 in the fixed comparison. The receiver needs the calibrated drive pattern and both reports. It needs no twin with identical noise.

**Matched calculation on the law.** With identical draws the second allocation still agrees because the previous committed reports agree. Both the second opening and close shift by $J$. The second loop readings agree since the impulse came after the first drift. Thus at visit three, writing $a=C_2/3+X_2/v$ in the offset arm, the field contrast must be the offset contrast plus
$$
\tanh(a)-\tanh\big(a+J(1/3+1/v)\big).
$$
Use this rule, the start of visit three and the offset records alone to forecast the field-arm appointments. The [independent decoder](challenge.py) uses the latest legal ordering. All 5,760 contact words agreed. Every one of the 67 changed allocations with identical inputs opposed the drive. The 187 other changed words already differed on entry. This exact prediction requires common noise.

**Does the arriving hand distinguish the change?** On [isolated crossings](NATIVE.md#2a--two-readings-on-the-same-crossings) the source selected above beat the other source for each mark and hand, with log ratios at least 98.83. Both operation orders and both turn rules remain explicit alternatives in the [detector](phase.py). All driven groups favoured the specified order. In the quiet pair trials two comparisons were unresolved. Spindle doubles gave 6.82 against reversal and Loom vacancies gave 6.13 against the other free turn. The hand is reset on reading. A detectable phase at arrival supplies neither a persistent internal clock nor a mass.

## Replay

[Collider revision](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72) · [Control receipts](../../unison_loom/paired_transport/loom.jsonl) · [Tests](test_paired.py)

The quiet and challenge manifest SHA-256 values are `9c267d5130d0fbd5541c4b17d239b9a6dd3def6bf11d0ebe8786473221a2970e` and `5e66ec1739a85a217adff88b661a41e7e6eff6ef6ed19a8a1577fed1da1aeae3`. Use a clean LF checkout, Node 22 and the OPH Python dependencies. Use fresh output directories. Each changed comparison uses the full Python law with Collider forward allocation, a different legal order, a NumPy settlement and independent Collider delivery. The native follow-up instead uses the full JavaScript law, ordinary NumPy and a replay with portable link arithmetic. The latter shares numerical primitives with the Collider. Host arithmetic and compression may change receipt hashes.

~~~sh
p=model.candidate_laws.unison_spindle.paired_response
python -B -m "$p.run" quiet "$COLLIDER" --workers 3
python -B -m "$p.run" challenge "$COLLIDER" --workers 3 --challenge
python -B -m "$p.read" quiet
python -B -m "$p.challenge" challenge
python -B -m "$p.phase" quiet challenge
python -B -m "$p.native" native --collider "$COLLIDER" --workers 3
python -B -m "$p.run" boundary "$COLLIDER" --workers 3 --boundary
python -B -m "$p.boundary" boundary
python -B -m "$p.run" work "$COLLIDER" --workers 3 --work
python -B -m "$p.work_read" work
python -B -m "$p.accounts" work accounts.json
python -B -m "$p.reaction.terminal" work terminal.json
python -B -m "$p.run" reaction "$COLLIDER" --workers 3 --reaction
python -B -m "$p.reaction.read" reaction
python -B -m "$p.reaction.calibrate" reaction
python -B -m "$p.run" transfer "$COLLIDER" --workers 2 --transfer
python -B -m "$p.reaction.transfer" reaction transfer
python -B -m "$p.deposit" receipts quiet challenge native boundary work reaction transfer
~~~

Compare the law-specific JSON lines with the deposited receipts. They separate native, quiet, challenge, boundary, work and [reaction](reaction/README.md) experiments. Each booking includes file hashes, receiver receipts and sufficient scores. The quiet and challenge summaries retain both hand variants and shared transfer statistics. The observed charge is in load units. The transfer response in these controllers cannot identify the inverse electric coupling in the [OPH area equation](../../../../extra/fine_structure_constant_derivation.tex#L131-L149). The calibration of a physical influence, current, area and time remains open.
