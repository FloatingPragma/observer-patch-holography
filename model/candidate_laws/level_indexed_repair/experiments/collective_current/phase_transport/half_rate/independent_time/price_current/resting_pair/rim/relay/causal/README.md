# Two local clocks time a gap with no intervening receipt

**2a and 2b · OW-03.** U receives payments 10 and 11 from P at consecutive intakes. In the [nine-grant run](../../probe/README.md) with neither capture and extra funding at 64164, those intakes span **two calibrated intervals**. Two more workers supply the evidence. The same calibration times a pair of return paths through X and D on all 120 releases.

[Reader](read.py) · [Free books](../../probe/nine.json.gz) · [Six calibration trials](../../../../portable/timing/README.md) · [Earlier prediction from X](../README.md)

## U’s missing interval

Use opening 54 on the first bounded Level 202 mounting, ordinary receipt order. An intake groups receipts before the next issues. U is 65180, P is 65157 and K is 65158. Each number below is an intake on that worker’s own book. Each arrow matches a payment by sender, recipient and directed ordinal since release.

| Ticket on each directed link | Payment to U | Return to P through K |
|---|---|---|
| 10 | P19 → U19 | P19 → K19 → P20 |
| 11 | P21 → U20 | P20 → K20 → P21 |

Apply the earlier six-control equations without a new fit. Each return through K takes one interval $\Delta$. The two passages from P to U take the same time, including handling, so they cancel when the observers compare dates. Thus $t_U(20)-t_U(19)=t_P(21)-t_P(19)=2\Delta$. U alone has no intervening entry.

The [alternating P and S test](../../TIMING.md) passes all 21 gaps in 96 of 120 releases. The other 24 remain misses of that test. Independently, measure each gap by a direct two-payment return or a signed path through matched earlier receipts. Add the handling and flight terms along each arrow and subtract them against the arrow. Use only comparisons implied by the controls. Of **2,520 gaps**, 2,485 direct returns and 25 further paths give $\Delta$. Ten paths give $2\Delta$. The longest search uses stations up to three links from U. Each path uses only the matched past of the later endpoint. Comparing those books afterwards does not imply U received their contents at that endpoint.

## A separate reading by D

Start from U’s first issue to C from intake 11 onward. Follow the next issue to each named neighbour after receipt. Compare U → C → X → H → X → C → U and U → C → D → Y → D → C → U. C, X, H, D and Y are 65183, 65176, 65165, 65178 and 65163.

X measures the interval from its intake funding the issue to H to its intake funding the return issue to C. D does the same with Y. For each span use the endpoint’s matched past among the other 30 calibration stations, **excluding U’s trial book**. Both use the same calibration. If $n$ is the local intake difference, the measured durations on this panel are

| Observer | $n=1$ | $n=2$ | $n=3$ |
|---|---|---|---|
| X | $\Delta$ (94) | $2\Delta$ (2) | $3\Delta$ (24) |
| D | $2\Delta$ (33) | $2\Delta$ (85) | $3\Delta$ (2) |

All 33 long single gaps at D have a direct witness. Follow D → 65173 → 65174 → 65173 → D with no intervening wait at any relay. Each outgoing passage paired with the reverse passage costs $\Delta$. This clock uses no X, Y or U trial record. For example, with both captures at 62094, X’s intakes 12 to 13 span one interval. D’s 10 to 11 span two.

On each main route the three pairs of opposite passages each cost $\Delta$. Waiting for a later intake adds time separately. C waits once on the return through X and never on the return through D. Neither route waits at its first C visit. Thus if the measured local spans are $L_X,L_D$, the elapsed times from the common departure intake are $3\Delta+L_X$ and $2\Delta+L_D$. Both routes end on the same ticket in 96 trials. In 24 the X route ends two intervals later. Treating D’s single gap as one interval would miss all 33 examples above.

## Why the two payers matter

The [unchanged rule](../PLAN.md) gives the departure, all five waits, the terminal ticket and the intake at U on 120/120. This is an archive check. All payer pairs repeat the corresponding six-grant trial and 119 entire [route summaries](../../timing.py) repeat.

Each regular intake here funds one issue per receipt. The next door advances after every payment. Count leading issues before any receipt, then find the first intake that can pay through the required door. A missed door costs three more credits. These local counts explain the discontinuity in the return.

* At X the first 18 receipts contain six each from C, H and J (65155). The 19th starts the seventh set. The outgoing issues to C occur at credits 1, 4, …, 19, 22. When J pays 19th the route’s H reply reaches X after credit 19 has already funded the seventh issue to C. X has 21 receipts by the end of the reply intake. It waits one intake for credit 22.
* H waits only on the H,J pair. With 18 credits on arrival H needs 19 to pay X. On C,J, X records those two payers together and H replies in its receiving intake. On trials where J paid X 18th, U had already funded its sixth payment to C before intake 11. The route uses the seventh.
* On the return at C the next payment to U costs credit 21 or 24. C has 20 or 23 respectively at the end of the incoming group. That last single-credit shortfall accounts for C’s wait.

The threshold argument explains the waits given the measured groups. Which groups accompany the two X payers remains specific to this preparation. [Changing the opening](../README.md#changing-the-release) can break that correspondence.

**Remaining ambiguity.** The controls assume repeatable handling by sender and payer set, flight by directed link, and a date shared within an intake. They establish elapsed spans under these assumptions. In $t_v-t_u=h_u(I)+f_{uv}$, add a small constant to every handling at one sender and subtract it from all flights leaving that sender. All comparisons and strict positivity survive. A measured wait between intakes is distinguishable from the cost of the passages, but the separate handling and flight times still need an independent issue-time reading.

Run `python3 -IBS read.py` here. It rescans both archives and checks the elapsed-time equalities by integer elimination. The path analysis is retrospective. It changes no earlier test or row grade.
