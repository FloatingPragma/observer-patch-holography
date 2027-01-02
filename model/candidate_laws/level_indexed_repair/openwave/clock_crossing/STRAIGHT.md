# Can straight flights reproduce a whole screen?

**2a and 2b · A competing account.** Even pooling every worker's signed payments, receipt counts, carried marks and pages admits stationary homes in flat three-dimensional space, prompt reception and the **same flight time on every working contact**. This holds on finite [ordinary openings](../../RULE.md) under both priorities and in the [eight-worker experiment](README.md) at 1486. The dates below belong to that reconstruction. The only clocks in the evidence are the observers' own.

## Equal distances

Use a regular icosahedron. Divide each flat face by repeated midpoint subdivision. [The screen](../../screen.py) uses just these side identifications. Its radial projection for display has no role in the contact rule. Give both registers of one triangle the same position.

Let $r$ be a small triangle's inradius and $\alpha$ the interior dihedral angle between parent faces. Move every small triangle centre outward along its parent face normal by

$$
h=r\,\frac{1-\sin(\alpha/2)}{\cos(\alpha/2)}.
$$

Inside a parent face adjacent centres stay $2r$ apart. Across a parent edge, the perpendiculars from adjacent centres meet at their common side midpoint. In transverse section the two inward rays make angle $\alpha$. Reflection exchanges the centres. Their separation after displacement is $2r\sin(\alpha/2)+2h\cos(\alpha/2)=2r$. Different centres stay distinct since their nearest points on the solid are their original centres. Set $2r=1$. Removing contacts preserves this property. The collector total has no position or receiving book.

## Relative delays suffice

Consider a release at opening or after clearance. Keep the native stock rule, cyclic doors, payloads and contacts. Each worker uses fixed delays for itself and its incoming neighbours. These supplied delays never enter a payment decision.

For $N$ working registers take any upper bound $B$ on issues in a release. The [implementation](../../engine.py) caps all journal entries at a billion. In subdivisions of one flight define

$$
S=4(B+1),\qquad U=4(N+1)S,\qquad D_u=(1+\operatorname{rank}(u))S .
$$

Here $U$ is one flight and rank starts at zero in ascending sender order, descending for reversed priority.

* Appoint workers with surplus on the first eligible lane at release and on the other lane $2U$ later. Preserve eligibility across clearances. Gaps between purchases are free.
* At an appointment decide the payments. Issue number $j=0,1,2$ leaves after $D_u+j$. It travels straight for $U$ and is recorded immediately. A sender with remaining surplus books a retry $4U$ after the appointment.
* An arrival from $u$ that leaves surplus requests an appointment after $U-D_u$. Keep an existing booking if present. Only arrivals and retries can wake an idle worker between releases.

**Why it works.** Index the alternating opportunities by $k$ for the proof. A live appointment has comparison date $2kU+e$ with $0\le e\le 2B$. Initial appointments have zero error. A retry preserves the error. Along a payment the delays add to $D_u+j+U+(U-D_u)=2U+j$. Thus each such step adds at most two, and a chain uses at most $B$ issues. The rule needs neither $k$ nor a common clock.

All issues at opportunity $k$ occur within the first $U/4$ of its interval. All arrivals follow one flight later, before the next opportunity. Since $2B+2<S$, senders arrive strictly in priority order even when sharing an intake. All requests for one receiver from this intake and its outstanding retry, if any, target opportunity $k+1$. Keeping one preserves the bound. Every skipped worker lacks surplus. Induction gives the same responses as [native service](../../service.c). The same local prefixes and deliveries give identical signed words, marks and pages by the [local update argument](../quiet_doors/SIGNED.md).

Arbitrarily many intervening silent opportunities need no signed entry. For a fixed decision function of full local history one can also appoint every worker initially, retry after each positive response and sleep after a zero until new input. A silent visit cannot change that function's next answer. An idle counter, private timer affecting decisions, unscheduled grant or mounted controller requires a separate argument. The proof assumes the two lanes, a common sender ranking, the specified releases and finite completion.

## Checks and limits

Run **python3 -IB straight.py** here with NumPy and a C compiler. [The check](straight.py) compares exact dyadic sides on complete Levels 0–5 and the 3,226 archived Level 202 homes. It checks that 1486 uses a restriction of those contacts. The local queue matches all **6,254** entries on Level 0 and **154,510** on Level 1 at default funding and seed, each under both priorities. It matches all **204** archived aperture runs. Reverse the timing rank while keeping the slot names fixed. In the first purchase of ordinary unmarked A with original hands, books **8, 38, 23, 10 and 3** change.

This preserves every recorded causal comparison. A flat light cone can allow additional communications for which there is no record. An exact embedding that also reflects incomparability would require a further proof. Relays can redirect copies. No free optical trajectory or measured bearing is inferred.

**What could defeat it?** Independently date the same local intervals at 19 and 40 across A and B. If their increasing dates transfer, the [three reversals](README.md#the-clock-observation) exclude static affine clock comparisons. Alternatively test a repeated direct echo with independent duration and turnaround bounds. Disjoint allowed round-trip flight intervals exclude a fixed range at fixed speed for those stationary endpoints. Neither test alone identifies gravity. That requires controlling motion and instrument response and predicting the measured change from the same independently observed source.
