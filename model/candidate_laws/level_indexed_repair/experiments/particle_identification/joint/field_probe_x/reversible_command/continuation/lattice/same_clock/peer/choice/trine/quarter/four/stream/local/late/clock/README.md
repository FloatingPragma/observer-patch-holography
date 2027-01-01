# Can both round trips keep the same duration?

**2a and 2b · Level-indexed repair · bounded Level 202 · seed 1478.** In the [late choice](../README.md) observer 0 pays both 3 and 5 and records one return from each. Compare two questions on copies. **On 0’s receipt clock, changing the question adds one tick to the return through 3 on the detour.** Observer 3 has the same signed payments in both questions, including the visit to 10. This tests how observers convert local handling and travel into a round trip.

Use B and C separately. In B the late unit at 8 gives the detour (D) and 10 the direct reply (J). In C the roles reverse. Let $T_i$ run from 0’s first issue to $i$ until its receipt from $i$. On the reference question (two then one) both trips take one receipt tick. Here are the changes $e_i$ on asking one then two instead.

| Intake priority | D through 3 | D through 5 | J through 3 | J through 5 |
|---|---:|---:|---:|---:|
| Ordinary | +1 | 0 | 0 | +1 |
| Reversed | +1 | 0 | +1 | 0 |

[Replay the clock comparison](https://ldc.floatingpragma.ai/?view=openwave&experiment=trip-change)

## A bound on any proposed clock at 0

Use common units across copies and monotone dates in 0’s book. Assume equal reference durations across sites and the same gap between the first issues to 3 and 5 across sites on the second question. Both follow for a clock computed from 0’s local record up to each event. The complete reference records match. The second questions match through both issues.

Let $g$ be the date of the return from 3 minus the date of the return from 5 on the second question. Subtracting the launch gaps gives

$$e_{3D}-e_{5D}-e_{3J}+e_{5J}=g_D-g_J,\qquad
\max |e|\ \ge\ |g_D-g_J|/4.$$

On D, 0 receives from 5, pays 7, then receives from 3. A clock resolving this span gives $g_D>0$. On J both receipts share an intake. Ordinary priority gives $g_J\le 0$, so at least one trip changes by $g_D/4$ or more. The [check](check.py) attains this bound with constructed dates and a tie on J.

**Reversed priority gives a stronger test for a clock that reads each entry immediately.** Both second questions have the same first four entries and the same mark from 5 on entry four. If dates use only that prefix, $e_{5D}=e_{5J}$. At least one trip through 3 then changes by $|g_D-g_J|/2$. With an intake spread at most $b$ the guarantee becomes $\max(0,g_D-b)/2$. The check attains half the gap when the direct intake ties, and zero when $g_J=g_D>0$. Reading the rest of the intake before dating its first receipt would invalidate the common-prefix argument.

## Which explanation fails?

Suppose $T_i=F_i+c_i H_i$. Here $H_i$ runs from receipt of 0’s issue at $i$ to its reply, including the detour if taken. The positive conversion $c_i$ and the total outer issue-to-receipt delay $F_i$ in both directions can depend on contact and late site. Hold them fixed between questions. No clock origins are shared.

At fixed site the entire signed words and local funding of 3 and 5 match between questions. Any handling time computed from these alone predicts four zeros. The bound excludes that combination under ordinary priority. The receipt table also excludes it under reversed priority.

**Check the extra register.** On its sole receipt from 0, observer 5 learns 0’s credit. The [direct return](../late.json.gz) confirms 43,858 versus 43,857 on B and 43,861 versus 43,860 on C, reference first. These pairs agree across sites. The late grant never reaches 5 before questioning. A response at 5 to that mark can change its turnaround. With a common conversion across sites the change cancels in the difference above. Even allowing distinct positive conversions, the same change cannot give zero on D and one on J in the ordinary table. Observer 0 sends to 3 before receiving either reply in both questions.

The table measures receipts. To interpret the difference physically, time the two turnarounds independently and test the conversions. Variable waits at fixed ranges, or extra timing records that distinguish identical payment histories, remain possible. The bound assigns no part of the change specifically to flight.

Run `python3 -IBS check.py` here for the [archived comparisons](../late.json.gz) and constructed controls. The [parent audit](../check.py) verifies the payment paths and funding cuts.
