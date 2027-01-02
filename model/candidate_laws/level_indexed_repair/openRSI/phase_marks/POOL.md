# Measuring work when the next grant arrives early

**2a and 2b · OW-19 calibration · bounded Level 202, opening 1486.** The laboratory starts its test grants while the unknown work is still clearing. With a calibrated start, **19 and 40 recover the work on each side with 32 separate probes left**. Observers 8 and 23 need 24. The latter pair can recover all four grants by keeping two payer counts too. Both thresholds are sharp for these counters and successive single grants at 10.

[Native experiment](acquire_pool.py) · [Payment records](pooled.json.gz) · [Proof and blind replay](pooled.py) · [Door translation](DOORS.md) · [Work reconstruction at clearance](../thermal/PROFILE.md) · [Why these work units matter](../thermal/CENTRAL.md)

## The comparison

Use shift, route and command zero, thresholds 113 and 118. Clear and give 72 separate one-unit grants at 10, clearing after each. Keep the two observers' receipt counts separately for each grant. These counts identify the start of the test without an opening label.

Allow arbitrary nonnegative grants at 21, 38, 10 and 3 in any legal service order. Add r known units at 10 inside that same run. In the new trials these units enter together after one service step with unfinished work. Continue to clearance. Keep just the total receipts of each observer over the combined run. Then give the remaining $72-r$ grants at 10 separately, clearing and reporting counts after each. The early boundary and the number of payments before it are hidden from the decoder.

The left side is 21 and 3, the right 38 and 10. Recover their totals for the combined run and subtract r on the right. This works whenever the **whole** combined run is bounded by clearances. The declared r matters. No test on the payment books can distinguish two labels on one and the same grant. Likewise an unreported unit already held at the opening can take the place of a new admission there. A clearance signal or equivalent boundary accounting is still needed. No silence interval certifies it here.

## Can the other seven certify that work has stopped?

There is a control in the calibration sequence. On the **fifth grant to 10**, only 10 records an issue. Its payment goes directly to 42. Mark the copy either just after this admission with the unit still outstanding, or just after payment. All seven other working books match. Even if one more probe is admitted immediately, the other sites see the same total receipt counts through clearance. Indeed the outstanding collector payment can be taken first in a legal serial order. By order independence the remaining payment totals and final doors are then identical. Every later count test agrees.

The reader checks this for every possible first probe site. The fifth payment is in both native records. There are three further predictions by the same argument. Immediately after the original clearance, 21, 38 and 3 each have a collector door next. A grant at any one of them gives the same obstruction when that worker is left out. This applies to reports of signed working payments and future counts. A collector report, a signal from the omitted site or other timing information could change it.

**A sufficient comparison.** At a matched service boundary after all its receipts have posted, each worker checks whether its admissions plus receipts since an agreed clearance exceed its issues. A yes means a spare unit remains. With every currently scheduled admission accounted for, all negative answers certify no remaining work on these sites. This uses local admission records. Only the flags need be disclosed. The common cut must be certified separately, and later grants can start work again.

## Derivation

Number doors from zero. For a worker u let h and k be the initial and final next doors. If u makes $N_u$ payments and sends $n_{uv}$ to v on one door j then for some integer $t_u$,
$$
 N_u=3t_u+k_u-h_u,\qquad
 n_{uv}=t_u+p_{uv},\qquad
 p_{uv}=[k_u>j]-[h_u>j].
$$
This follows by counting complete turns and subtracting the initial partial turn. Use the formula for individual worker links only. The two outlets to 42 on a leaf are separate.

**Find h and k.** On all 2,080 possible cleared reports the replay computes one legal serial response per grant, using [order independence](../../RULE.md#1--substrate-and-local-transition). The 72 calibration replies distinguish every initial report for either pair. Advance to the end of those replies to obtain h. The four detectors receive no external grants. Each issues once per receipt in total and can therefore recover its own k by advancing h by its receipt count modulo three. For every possible k tabulate these local doors and the following probe counts. All 2,080 keys differ after 32 probes for the outer pair or 24 for the inner pair. This uses no information about the order of the hidden admissions.

**Read each side.** Write $(a,b,p,q)$ for $(19,8,21,3)$ or $(40,23,38,10)$. At a and b the recorded counts are $N_a,N_b$. Since a receives only from b,
$$
 N_a=t_b+p_{ba}.
$$
Either count now fixes both. Since b receives from a, p and q, it also fixes
$$
 S=t_p+t_q=N_b-t_a-p_{ab}-p_{pb}-p_{qb}.
$$
For a central worker u define $e_u=k_u-h_u-\sum_{v\to u}p_{vu}$. Payment conservation gives central grants $3t_u+e_u-\sum_{v\to u}t_v$. Thus one side receives
$$
 3S+e_p+e_q-2t_b-S_{\rm other}.
$$
To distinguish the individual grants, b counts receipts from p in the combined run. Subtract $p_{pb}$ to get $t_p$ and use S to get $t_q$. This step requires only two additional counts, from 21 at 8 and from 38 at 23. These formulas implement the two-pair work reconstruction. The new point is how little separation of the later grants it requires.

## One fewer probe

The totals include the r early test units and are in order 21, 38, 10, 3. The answers in the last column are increases in the named counters. The two rows of each comparison use the same r.

| Combined grants | Counters | Combined reading | First different probe | Answer |
|---|---|---|---:|---|
| 13, 9, 41, 20 | 19, 40 | 11, 14 | 32 | 0, 1 |
| 14, 8, 41, 20 | 19, 40 | 11, 14 | 32 | 0, 0 |
| 11, 13, 53, 15 | 8, 23 | 35, 50 | 24 | 0, 1 |
| 12, 12, 53, 15 | 8, 23 | 35, 50 | 24 | 1, 1 |

In each pair a single unit changes from 38 to 21. The first pair was run with r = 40 and 41. At 41 even the entire ordered outer payment books match over the combined run and all 31 remaining probes. The second pair was run with r = 48 and 49. At 49 the outer counts also match at 11 and 17. The two payer counts are 12 and 14 in both cases. All four counters agree through probe 23. The detailed inner books differ. The lower bound for that pair is specific to the stated counts.

The [replay](pooled.py) tests both intake priorities. Reverse traversal must reproduce every byte. It resolves the combined inputs before consulting the admission totals. This calibrates admitted work in grant units. Conversion to physical energy and the gravitational response remain open. The probes are interventions on the service. Their sequence provides no independent duration.

Run `python3 -IBS pooled.py` in this folder. With the native dependencies installed, run `python3 -IB acquire_pool.py`.
