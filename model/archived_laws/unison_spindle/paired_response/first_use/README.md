# Can the field act back while repair still settles?

**Yes in a modification of Unison Spindle with one bit of memory at each home.** At the first meeting of a single with a vacancy or double, let the measured field affect the exchange. Later meetings of that single use the ordinary fair comparison. On 16 new level 2 settlements earlier records predicted which exchanges were likely before either current report was revealed. An independent set of meter readings resolved the contribution of the exchanges to the field.

[Settlement proof](SETTLEMENT.md) · [Plan](PLAN.md) · [Allocation](rule.py) · [Measurements](report.py) · [Hidden reports](forecast.py) · [Checks](test_first.py)

The [matched Loom control](../../../unison_loom/paired_transport/README.md) uses the same changed allocation. Both original laws keep their fair comparison. The responses in this experiment belong to the changed rules. The final law remains open.

## 1 · Substrate

The [one fair repair theorem](../../../../../flagship/from_observer_consensus_to_standard_physics.tex) requires a fresh decision from the entering loads with equal chances for the two odd outputs. A common shift of the two opening meters cancels from their difference. An ordinary load therefore cannot respond to that shift through this decision. Our change lets the decision depend on a preceding local record and the common reading. Conservation and equalization stay in place. The locality and fairness hypotheses of the theorem no longer hold in their original form.

**Why limit feedback?** On the native preparation a process that preserves the opening distribution at every pass has probability at most $7.553\times10^{-18}$ of reaching consent by pass 10,000 at level 2. This obstruction also applies to the simple proposal of redrawing the two loads from their opening weights conditional on their sum. It does not apply to the ordinary irreversible repair. See [the calculation at fixed and varying total](SETTLEMENT.md).

**Which information can change a later repair?** Initially each single is eligible. A vacancy and double always become two eligible singles. At a single's first meeting with a mark, spend its eligibility even if it stays. An exchange leaves the single ineligible at its destination. Two singles leave their own bits untouched. Either home can reconstruct its bit by comparing the positions of its most recent strict loss and most recent odd meeting. The [inbox reader](rule.py) checks this reconstruction against all reported choices.

With $n$ homes and total load $n+Q$, at most $n-|Q|$ decisions can use the field. The [proof](SETTLEMENT.md#which-feedback-can-this-proof-tolerate) gives a polynomial bound on the mean number of passes even if each of those decisions is arbitrary and depends on the past. It uses a connected graph, schedules fixed independently of the coins and fresh fair choices elsewhere. A separate bound permits a limited number of restorations of a lost pair. The present experiment has no restorations.

This separates a design constraint from its implementation. The one bit is a sufficient choice. A general law can use other ways of bounding how much it changes probabilities of long unsettled histories.

## 2a · Observer measurements

**With the current mean visible.** At the first use take the [work comparison](../WORK.md). For entering upper minus lower load $s=\pm1$ and opening mean $O$, an exchange has probability

$$
p=\tfrac12\exp[-\max(0,1+sO)/3].
$$

The opening difference supplies the draw. At any later odd meeting of that single the probability is one half. Hide the difference and the outcome. Score each forecast against always choosing fairly, using the work comparison every time and reversing the field on the first use. These are log likelihood ratios in favour of the proposed rule.

| Level and mark | Odd meetings | First uses | Moves on first use | Always fair | Always work | Reverse field |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 vacancy | 1,151 | 260 | 83 | 18.99 | 62.80 | 19.69 |
| 1 double | 1,207 | 285 | 99 | 20.01 | 64.83 | 35.97 |
| 2 vacancy | 26,780 | 2,471 | 870 | 219.64 | 2,236.07 | 426.92 |
| 2 double | 25,359 | 2,435 | 845 | 219.99 | 2,057.62 | 399.34 |

All eight level 1 and sixteen level 2 preparations per hand reached consent, in 4 to 26 and 12 to 303 passes respectively. The 5,451 first uses and 169 unused rights account for every final single. The joint scores were 478.63, 4,421.32 and 881.92, respectively.

These scores describe the recorded run. Small differences in floating-point arithmetic can change the field readings over many passes. A replay on macOS reproduced the event counts for all 24 preparations and gave joint scores of 478.71, 4,431.56 and 881.98. All three comparisons still favoured the first-use rule.

### With both current readings hidden

Use a separate panel of sixteen level 2 preparations with each hand. Keep the first 52 writes or through earlier consent. Before the first write predict zero incoming field. For later writes reconstruct the entering component $e$ from the first opening differences and the strictly preceding transfers with the calibrated link recurrence. At a contact use the two entering loads and their earlier local words. No current opening report enters the forecast. This is a reconstruction on delivery. The test does not establish that the receiver possessed all inputs before the event.

Averaging the first use probability over the hidden mean $O$ of variance three gives, with $f=se$ and standard normal distribution function $\Phi$,

$$
p(f)=\tfrac12\left[\Phi((-1-f)/\sqrt3)+
e^{-(f+1/2)/3}\Phi(f/\sqrt3)\right].
$$

This follows by splitting the Gaussian integral at $sO=-1$ and completing the square. A numerical quadrature checks the expression. Two implementations of the recurrence agreed within $4\times10^{-11}$ on the scored inputs. The controls set $e$ to zero, replace it by the cumulative preceding transfers on this edge without the loop response, or reverse its sign.

| Mark | First uses | Expected moves | Moves | Zero field | Transfers alone | Reverse field |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Vacancy | 2,621 | 924.37 | 925 | 4.66 | 7.13 | 22.44 |
| Double | 2,150 | 758.65 | 758 | 4.51 | 2.17 | 17.65 |
| Both | 4,771 | 1,683.02 | 1,683 | 9.17 | 9.29 | 40.08 |

The last three columns use the forecasts at individual events. Each pooled score exceeds the planned threshold $\log 1000$. Separate groups need not clear it. For example the first booking, L2-1670002, gave only 29 double moves against 36.81 predicted and favoured zero field on vacancy moves. The pooled result measures discrimination over repeated preparations.

Under each specified alternative, conditional on earlier records, the expected probability ratio for the next eligible choice is one. Use factor one elsewhere and after consent. Multiplication and the probability bound for a nonnegative process give risk at most 0.001 per specified rival reaching this threshold when that rival is true. Both comparisons use the supplied fresh Gaussian draws. The replay is pseudorandom.

### Do the transfers also change the field?

Use the separate closing reports $C$ and corner reports $z$ with the [signed incidence](../../../unison_loom/BALANCE.md) $B$. For first use moves of one kind let $g$ be their signed unit transfers, zero elsewhere. Multiply the closing change plus $Bz$ by $g$ and sum. Start with a known zero before the first close. Divide by the number of moves. The recurrence predicts gain one on this scale.

Given the transfers and opening reports, the closing and corner errors remain fresh. They do not enter any decision. Before dividing by the move count the variance is

$$
3\sum_t\|g_t-g_{t+1}\|^2+(39/25)\sum_t\|g_t B\|^2 ,
$$

with a zero row after the last observation. This counts shared closes and corners before squaring. The [calculation](../work_read.py) gives gains **1.078** for vacancies and **0.952** for doubles. Simultaneous 99% intervals are 0.868 to 1.288 and 0.723 to 1.180, respectively. Both include one and exclude zero. The reverse measurement uses the same moves as the forecast. These are separate comparisons with their own error allowances.

### Can the unit transfer pay for a pair?

A [second count](contrasts.py) uses the complete delivered records of all 40 preparations, including the contacts after the forecast window. Group them by the gain of the lower address. Omit meetings of equal loads. This is a question about identification raised after the forecast.

| Change | −1 | 0 | +1 |
| --- | ---: | ---: | ---: |
| Loss of a vacancy and double | 713 | 0 | 696 |
| First use | 1,809 | 6,660 | 1,780 |
| Later odd meeting | 21,354 | 43,291 | 21,492 |

Every preparation contains every nonempty comparison in the table. In particular, a hold on first use spends the opportunity without moving any load. An ordinary later hold does neither. Both give zero transfer.

Consider a proposed local balance with additive costs. Take a spent single as the reference. Give a fresh single excess cost $h$ and the two marks costs $m_-$ and $m_+$. Write $M=m_-+m_+$. After all other work is accounted for, the predicted payments to a receiver are

$$
Y_{\rm loss}=M-2h,\qquad Y_{\rm first}=h,\qquad Y_{\rm later}=0 .
$$

Indeed a loss creates two fresh singles, first use consumes one opportunity even on a hold, and a later exchange only permutes the labels. If the **signed unit transfer alone** determines the payment, the later row forces the payment to vanish at all three gains. The first and loss rows then force $h=M=0$. Hence a positive additive pair cost requires something beyond this transfer in such a balance. This argument allows the actual field work to depend on the entering field. It does not equate that work with a function of the transfer alone.

**What would suffice?** Suppose an independent meter reads each payment plus the same unknown offset for a given signed gain. At zero gain subtract the later hold reading from the first hold reading to recover $h$. At either nonzero gain subtract the later move reading from the loss reading and add $2h$ to recover $M$. The other sign gives a check. Losses alone leave $(M+2t,h+t)$ indistinguishable for every $t$. Even both contrasts leave $(m_-+t,m_+-t)$ indistinguishable. These statements concern exact responses or conditional means after accounting for other work. Additional offsets specific to the type of event would invalidate the subtraction.

The available meters resolve a field increment. They do not measure those residual payments. The [choice rule](rule.py) uses neither proposed cost. Assigning different costs on paper leaves the same records. The table identifies where to look for an independent reading and supplies no mass value.

## 2b · Shared evidence

The recipients were 0 and 79 on level 1, and 0 and 319 on level 2. Both checked the whole active history and the seals. The 80 complete executions include both hands. The two hands gave the same ordinary packets in every matched booking. Count the resulting 40 ordinary histories once. A mark here is a vacancy or double in a transaction. The experiment establishes neither particle identity through a collision nor an independent clock.

**What would change the interpretation?** This construction spends each right once. The field can influence a mark moving through fresh singles and lose that influence on revisiting used ones. A claim of persistent motion would have to survive that change. Test the same preparation on previously visited routes and on fresh routes with equal incoming fields. A rest energy would also need a measured recipient of the energy released at strict loss or an independent inertial measurement with calibrated clocks. Whole path selection under A3 and quantum probabilities from repair remain open. No assessment of either original law changes.

### Replay

Use the [paired replay environment](../README.md#replay) and Collider commit `b07fd7d1359da63afd2a4ce163e7583ede3d5e72`. The Python allocation computes the winners. The Collider applies the forward transfers and checks delivery. The Python replay uses the opposite legal order and a scalar comparison. Check the [bookings](PLAN.md) and use separate empty destinations.

~~~sh
p=model.candidate_laws.unison_spindle.paired_response
python -B -m "$p.run" "$FIRST" "$COLLIDER" --first --workers 2
python -B -m "$p.first_use.report" "$FIRST" first.json
python -B -m "$p.run" "$SECOND" "$COLLIDER" --forecast --workers 2
python -B -m "$p.first_use.forecast" "$SECOND" "$COLLIDER" forecast.json
python -B -m "$p.first_use.contrasts" "$FIRST" "$SECOND"
~~~

| Manifest | SHA-256 on this run |
| --- | --- |
| First panel | `d76c5fb2bcd350a2540f4b0d55adc0fb8a67f597c586522f0dfa74dc1a26a3d7` |
| Hidden reports | `61288d345ce1c1f41f53d984a48d5515d322858468a06404d91be231ca9577f1` |
