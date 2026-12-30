# How long do the nine replies take?

N (32674335) hears from K (32674328) every three local credits. On the [weighed B release](BOND.md), the last gap spans **32.6 times the first** under a repeatable local response. The unit comes from two receipts at N in a separate experiment. It includes the time spent handling each payment.

These are finite comparisons on bounded Level 202 under level-indexed repair v0.1. The final law remains open. The stations, supplies and starting doors are prepared. The same timing result holds when each station may respond differently after the same payer repeats alone. A [three-intake alternative](#what-can-change-the-answer) changes the third span. An independently calibrated proper clock remains open.

## 2a · What N reads

Use [18 separate releases](WEIGHED_PERIOD_PLAN.md). On the first, seed 194, N hears K at credits **7 and 10**. Between these receipts N pays K on that contact for the third time. Call this span R. Register B (32674330) pays N at credit 9. Write h for the part of R from credit 9 to 10. Thus 0 < h < R.

On the free release one captured grant funds the entire flight. No timing pulse enters that release. N records the following answers.

| N credits | 1–4 | 4–7 | 7–10 | 10–13 | 13–16 | 16–19 | 19–22 | 22–25 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Transfers on the linked path | 10 | 26 | 54 | 90 | 134 | 190 | 250 | 326 |
| Span in units of R | 5 | 13 | 27 | 45 | 67 | 95 | 125 | 163 |

**Why the pulse purchases matter.** The flight books alone admit eight equal gaps. Give every passage duration one except seven immediate rebounds. The [reader](weighed_time.py) lists the seven additions and obtains 326 for every gap. The flight is a single chain, so each issue can fall strictly between its funding receipt and its delivery. Transfer counts alone cannot choose the second row.

**A second test with N's answers hidden.** Follow the [two-payer plan](WEIGHED_FORK_PLAN.md) on seeds 212 through 214. Give the reader all books except N's. For each B or K payment to N trace back at most eight passages. Keep a shortest path to each ancestor. Never travel through N or start on a payment from N. Compare two paths from a common receipt. Suppose the K path has 2m more steps than the B path. Test by elimination whether the K receipt date minus the B receipt date must equal h + mR. Where this holds, predict B first for m ≥ 0 and K first otherwise.

| Seed | Pairs tested | B first | K first | N credits of fourth payments from B and K |
|---|---:|---:|---:|---|
| 212 | 87 | 49 | 38 | 12 and 13 |
| 213 | 142 | 80 | 62 | 12 and 10 |
| 214 | 146 | 85 | 61 | 12 and 10 |

All 375 comparisons follow and match the withheld books. The pairs share paths. The fourth payments reverse order, ruling out a fixed preference alone. Counting the shorter branch first and using N's priority on a tie also gives every answer. These are predictions of relative order from other records after settlement. They cannot distinguish those two explanations. The three books by themselves lack at least one passage type on each of the eight gaps.

## 2b · From shared payments to durations

Use the [individual payment hypothesis](PAYER.md). Match an issue to a receipt by directed contact and ordinal. For every payer p in an ordered intake S at u, give the passage from that receipt to the next recipient v a positive delay D(p,u,S,v,b,j). Here b is the number of immediate issues, capped at three, and j the zero-based slot. Each of the first b issues supplies a comparison with every receipt in S. Delays repeat for identical arguments. The dates of receipts in one intake may differ. Skip the first intake at each station in the 18 calibration purchases because an empty station may keep a grant. The occupied flight stations can respond from their first receipt.

In each purchase assign each receipt its own date variable. The date difference across a passage equals its delay. Along two paths between the same events the signed sums must agree. Eliminate dates along a spanning tree in each connected component. Each extra edge gives a circuit equation. The 284,979 passages supply 105,184 nonzero equations. No dates match across releases. A parity check selects a smaller set of original equations for speed. Every implication uses exact elimination over the rationals. A failed reduction on the subset alone would establish no exclusion.

R is the sum of the two measured delays through N's intervening payment to K. To express h, take the delay from credit 9 to the receipt of N's fourth payment to K and subtract the delay from credit 10 to that same receipt. To prove a span of nR, sum the delays between the two recorded answers and subtract n copies of R. All eight differences reduce to zero using only the calibration equations.

**An independent consistency check.** Give a passage from p through u to v the formal delay 16 plus the position of u in v's priority list minus the position of p in u's list. These numbers serve only as an existence proof. Propagate offsets inside each component. Leave one free shift per component and give issues their own dates. Require each book entry to follow its predecessor by at least one and each delivery to follow its issue by at least one. The checker solves these inequalities on every release. It uses none of those example dates to infer a span.

**Where the factor of two comes from.** Write d(a,u,b) for a single intake from a followed by a single issue to b. At u put T(a,b) = d(a,u,b) + d(u,b,u). On a gap every used contact is paid once each way. At each station the incoming neighbours map to the outgoing neighbours as a permutation. If each cycle of this permutation has T sum equal to its length times R, the local sum of d equals the sum for straight rebounds. Indeed the added reverse terms occur once per used neighbour in either case. The two opposite rebounds on each bond then sum to R. This gives one R per pair of payments.

The [planned local check](WEIGHED_PERIOD_PLAN.md) has an exception. Of 818 cycles on the final gap, three involve a rebound from 33358340 through 33358343 back to 33358340. Its coefficient vanishes in every calibration circuit. Those equations leave it free. Small changes preserve strict order by continuity on these finite books. The flight never uses that rebound. The direct eight reductions avoid it.

## 1 · Does one more intake change a delay?

Allow a separate delay for each passage when the last two recorded intakes since release are the same single payer. The original purchases miss K hearing N twice alone and paying 32674307 on the second receipt. The flight uses it in the first gap. That delay could grow freely on the single chain.

The [three-branch experiment](WEIGHED_REPEAT_PLAN.md) supplies a comparison for each of the 32 repeats. At the centre p the first outgoing payment goes to u. Three neighbours then pay p together. The next three exits supply three paths to the same later payment. On each path a neighbour pays through its two other doors in turn, gets both replies and pays p. Only u has just heard twice from p alone. The extra purchases use ten occupied registers each. Match every arm from u's first return to p's third payment to u. Each has seven passages. The [reader](weighed_repeats.py) checks their exact ordinals.

Refit the equations with separate delay variables for repeats, using the original 18 purchases and the 32 forks. They force equality of the ordinary and repeat delays for all 32 required comparisons. The eight spans follow again. This test permits one specific memory bit.

### What can change the answer

Station 32674323 hears single payments from 32674332, 32674326 and 32674332, in that order. On the third it pays 33360908. This occurs once after transfer 58 on the flight and never on any of the 53 other releases. Add a positive wait before that issue whenever this pattern occurs. Shift the subsequent single chain by the same amount. Every book and calibration survives, and the 27R span increases. A comparison that repeats this history on one of two branches meeting at the same payment could test that extra wait.

The original capture and a local replacement produce identical free books. The instrument times a supplied flight and includes handling. Identifying the excitation and measuring its inertia require independent readings.

## Replay

Run the following scripts here. The first two commands use only the books. The last two use the native environment and compare radius 24 with radius 26 and reversed enumeration. Every used station retains its physical doors and priorities. Only a native collector can absorb an exit.

```sh
python -IBS weighed_time.py
python -IBS weighed_repeats.py
python -IB weighed_pulses.py
python -IB weighed_pulses.py --repeat
```

[Pulse archive](weighed_pulses.json.gz) SHA-256 `708816b97c62e8e0a53eb1ac44fb21cbf788133f9a8c572663eeae3e2dd0a74c`.

[Three-branch archive](weighed_repeats.json.gz) SHA-256 `18a389d8826d1e2801c0b02f25c753e8cb5525079017aec1628907fbb09e15f3`.
