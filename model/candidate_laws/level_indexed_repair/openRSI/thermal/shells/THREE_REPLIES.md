# A reading at 3 predicts a comparison at 19 and 40

**2a and 2b · bounded Level 202 opening 1486 · OW-26 and OW-27.** On three purchases with identical signed books at 3, a count carried to 3 by **receipt 28** distinguishes the three eventual readings at 40. This selects different predictions for a survey, free fall and a tangent light ray. The receipt and the predicted payment totals are checked. The geometric measurements remain to be made independently.

[Purchase and control plan](THREE_REPLIES_PLAN.md) · [First two histories](rate_transfer.json.gz) · [Third history and all replies](three_replies.json.gz) · [Reply replay](three_replies.py) · [Clock replay](marked_time.py)

## What reaches 3 before the end of a purchase?

Use C and D from the [transfer test](PAID_REPORT.md) and the middle row E. The grants to (3, 10, 8, 21, 38, 23) on E are (520, 403, 95, 6, 1, 15). Each block has 104 repetitions without resetting. All three have 198 receipts per purchase at 19. The cuts, 520-unit grants and **156,832 signed postings at 3** coincide within each priority. The end marks carried by those payments tell a different story.

| Trial | Latest 40 count reaching 3 at posting 70 | Final receipts at 40 per purchase | Required squared duration at 3 in count units per purchase |
|---|---:|---:|---:|
| C | 135 | 150 | 517 |
| E | 132 | 147 | 4081/8 |
| D | 129 | 144 | 2013/4 |

At that posting 3 has received twice in the same intake, once each from 8 and 10. Both incoming doors are exhausted. Match each incoming entry with its sender's issue. Follow the [service rule](../../../service.c) that passes the largest known count at each transfer. The [reader](marked_time.py) reconstructs the latest 13, 10 and 7 new receipts at 40 on top of 122 at clearance, from the eight signed books. At 3 the local instrument reads the committed maximum. The archive stores raw endpoint marks only at 19 and 40. This interior comparison follows by replay. It uses no new grant. Adding 15 here works on this menu. The formula has no general calibration beyond it.

## One local test of both gravity predictions

Keep the [stationary band and matched endpoint clock assumptions](PAID_REPORT.md#why-all-eight-clocks-are-constrained). At **19** independently survey the fractional spreading of nearby radial lines $h=(dr/d\ell)/r$ on C and D. Measure [the initial turn P](TANGENT.md) of a tangent light ray in units of h. At one fixed station measure the inward fractional areal acceleration J of a probe released from rest on C, E and D. Do not use the fitted geometry to generate the observed readings.

The comparison is

$$
Q=\frac{J_E-J_C}{J_D-J_E}
  =\frac{h_C^2}{h_D^2}
  =\frac{3-2P_D}{3-2P_C}.
$$

The last equality requires $1-3\lambda r_{19}^2\ne0$. If it vanishes both turns are $3/2$ and the spreading test still works. The turn comparison is for 19. The J ratio is unchanged at every fixed radius in the same band.

| Trend in fitted mass from C to D | Necessary Q | If changes on the original funding line follow the named fraction |
|---|---:|---:|
| Increasing | $1<Q<201/197$ | $581/580$ from 3 |
| Decreasing | $28/31<Q<24/25$ | $111/116$ from 10 |

**Derivation.** Write L and R for the two end counts per purchase. Here L is fixed and R is equally spaced. In the [transfer calculation](PAID_REPORT.md#what-to-compare-in-free-fall), $z=13(L-R)/(5(L+R))$, $D^2\propto (L+R)(1+Bz)$ and $D^2 M$ is also affine in L and R. Here D in the formula for duration denotes the block normalization. Thus J is a ratio of affine functions of R with denominator proportional to the squared normalization. Subtracting consecutive values gives $Q=342(1+39B/95)/(348(1+52B/145))$. This increases with B. The original line requires $5/13<B<1$ or $-1<B<-5/13$ respectively. At 19 fixed L gives $h^2=F^2/r^2\propto1/D^2$. Finally $(3-2P)F^2=1-3\lambda r^2$ by the tangent launch equation.

Add the balanced trial O to cancel even B. Fractional linear maps preserve cross ratios. With the observed z values $0,52/145,221/575,39/95$ the prediction is

$$
\frac{(J_E-J_O)(J_D-J_C)}{(J_D-J_O)(J_E-J_C)}=\frac{17}{9}.
$$

These are predictions for specified measurements. Changes in the extent of the source or the placement of the stations could invalidate the transfer. The same counts admit both mass trends. Identifying a source energy, ruling in the geometry and deriving G remain separate tasks.

## Control using only the signed book

Suppress the delivered mark at the reader. Observer 10 can report R to 3 after clearance by varying the admissions to 10. The controller, schedules and code are supplied. For the three settings below the total budget stays 23. At the first service boundary where the issue threshold has been reached or crossed, give 10 the remainder of the budget.

| R | Initial grant to 10 | New issues at 10 required | New signed posting at 3 |
|---:|---:|---:|---|
| 150 | 1 | 1 | 18 is a receipt, 23 is from 10 |
| 147 | 17 | 23 | 18 is an issue |
| 144 | 21 | 29 | 18 is a receipt, 23 is from 8 |

At both priorities each setting returns 13 receipts and 13 issues. The three schedules were tested on each of the three histories. Holding the schedule fixed leaves 3's new signed book unchanged. Switching schedules changes the decoded answer. The first two settings with a total of 19 fail to separate. At 20 they separate. The earlier [39-unit experiment](PAID_REPORT.md#one-actual-reply) restricted the timing choices.

**Lower bound.** Give only 10 additional units. Fix the total and allow arbitrary nonnegative integer admissions between committed updates. Observe only the sequence of 3's signed postings through clearance. Pool admissions just before the next service of 10 since nothing else spends 10's stock between its visits. Step once on each side, starting at the side of 10. Any initial empty visit on the other side makes no entry. Retain each distinct tuple of doors, excess stocks, cumulative budget and signed prefix at 3. These determine all future signed continuations for that priority. Delivered marks do not control service. At zero excess allow any further positive admission within budget, ignoring empty waits.

The exhaustive replay reaches 503 such tuples per priority. The numbers of different final words are **one** for each total through 19, **two** at 20 through 22 and **six** at 23. Thus 23 is optimal for three messages on this restricted detector. With the delivered count available the extra cost is zero on the three histories.

Run `python3 -IBS three_replies.py` and `python3 -IBS marked_time.py`. The [native comparison](acquire_modular.py) with `--three` reproduced both priorities and reversed traversal. The controls establish communication and timing constraints. No payment path is identified with freely travelling light.
