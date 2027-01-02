# Can the pulse slow the next turn at 19?

**2a and 2b · Bounded Level 202, seed 1486.** On the [three probes](../THREE_PROBES.md), 19 reads a report from 40. The next two payments from 19 take part in two further comparisons. Under the [timing assumptions](../TIES.md) with the two dates below freed, the first burst can move earlier by up to one handling interval. It cannot move later. The second must be back on schedule. This tests one proposed clock for the [pulse model](../FIT.md).

[Read the records](read.py) with `python3 -IBS read.py`. For each setting compare both priorities and each of the three marked returns. There are 672 such pairs, 168 bright and 504 blank, on 448 histories. The comparisons share histories. The reader checks the fitted dates against the signed books, reports, grants and stopping bills. The date assignments belong to the fit. The reversals are recorded.

## Two comparisons

Keep the worker responses, readiness, other bursts and common flight $f$ of the fit. Write $h$ for prompt handling, in units with $f+h=2$. A worker recovers after four units. Priority reverses only simultaneous arrivals and has no effect on the dates or the two shifts. On one marked return put zero at 8's issue to 19. Let the next two well-funded bursts at 19 occur at $2+p$ and $6+q$, with all three payments together in each. These are dates on the comparison chart.

* **19** receives the payment at $f$ before the next burst. Intake wins an exact tie. Hence $p\ge -h$.
* **8** has zero spendable units after the issue at zero. Its only new receipt before paying 21 is from 19. A grant triggered by that receipt joins the same response. Therefore 8 pays 21 at $\max(4,2+p+f+h)$. **38** still pays 21 at four. No altered payment can reach 38 before then. The earliest altered departure is at $f$. Its shortest route to 38 goes through 8 and 21. Even the first changed response from 8 is no earlier than four, leaving a positive travel interval to reach another site. At 21 the order of 8 and 38 reverses with priority. Equal flights therefore force $p\le0$.
* **21** now has unchanged inputs and pays 8 at six. At 8 the order of 19 and 21 reverses with priority, with 3 also present in 128 pairs. Thus $q=0$.

The bounds are sharp. For $-h\le p\le0$, 19's moved burst still carries the same reports. Its sole internal payment reaches 8 between $2f$ and $2+f$, strictly after zero and before four. No other intake intervenes. The receipt and any triggered grant stay at the same local entries, and 8 recovers at four. All subsequent entries and bills therefore stay fixed with $q=0$. Positive flight and handling with any split still work. For $f=h=1$, half a unit early followed by recovery passes. Half a unit late loses the reversal at 21.

## What this tests about gravity

In the [conditional curved fit](../FIT.md#the-spacetime-description-with-gravity), use $f=h=1$. Consider an independent oscillator timing 19's next burst by **four proper units** since its last burst at $-2$. Centre a positive pulse at receipt time one, starting after $-2$. Keep the other apparatus phase-controlled and the null travel times unchanged. The oscillator accumulates $\int_{-2}^{2} dt/F<4$ because $F\ge1$ and exceeds one during part of this interval. It would delay the burst, failing the first reversal even at arbitrarily small positive intensity with the assumed exact tie rule.

This excludes that clock assignment on the bright histories. A phase-controlled sponsor passes in both flat and curved descriptions. Finite coincidence windows, compensating changes in link or relay delays, or a different clock apparatus need separate tests. The paid records alone establish neither a proper time shift nor a bent bearing or a free fall.

## If every station uses proper time

A third comparison tests a stronger extension. Suppose the [same pulse](../FIT.md#the-spacetime-description-with-gravity) spans the eight laboratories, with $f=h=1$ and all sponsors and workers using their own proper time for periods, handling and recovery. Use one isolated pulse, with the earlier preparation unchanged. Choose the origin at 8's **nominal** marked issue and let $-1<u_0<0$ be the leading phase of the pulse, $u=t-Z$. The sites have the positions in the [chart](../fit.py). At each fixed station $d\tau=dt/F(u)$. Null links retain unit coordinate flight. On a bright setting $F=1$ up to $u_0$ and $F>1$ afterwards including the linear continuation.

* At height zero 38 has no spendable balance, last paid at $-8$, and next receives from 21 at $-1$. These events precede any altered emission. It pays 23 after one unit of proper handling, at a date $x$ satisfying $\int_{-1}^{x}du/F=1$. Hence $x>0$.
* At height $-1$, 40 last paid 23 at $-4$, with phase $-3$. By date $x$ its clock has advanced
  $$
  \int_{-3}^{x+1}\frac{du}{F}=2+1+\int_x^{x+1}\frac{du}{F}<4.
  $$
  Its next payment must reach 23 **after** the one from 38. The reversed priority books place 40 **before** 38 at that comparison in all 168 bright pairs. This contradicts the proposed timing even if the intensity is very small, provided priority can reorder only exact ties.

The same ordering holds if just those two timers use proper time with the same prehistory. A blank gives equality. Extending the pulse over the bench and timing electronics by proper clocks are additional hypotheses. This test preserves the original phase-controlled fit. It supplies no independent bound on how finely a physical detector distinguishes arrival times.
