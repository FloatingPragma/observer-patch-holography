# Can a clock measure a sign's work before cancellation?

These clock predictions are conditional on Duet’s supplied Born probabilities and hand updates. The integer work identity uses the bills alone.

**On Duet Gradient, it can distinguish zero, one and two transferred halves on the specified contacts.** The third payment leaves a tie. The same test on ordinary Duet sees no extra price away from the contact. This is a new memory rule on the complete level 0 sphere. The final law remains open.

[Plan](PLAN.md) · [Rule](candidate.py) · [Releases](run.py) · [Clock reader](read.py) · [Uninterrupted releases](free.py) · [Checks](test_gradient.py) · [Clocks that agree across routes](aligned/README.md)

## 1 · Substrate

[Duet Joint](../duet_joint/README.md) weighs a packet after collection. Here a pair of signs is still present when two other homes read the crossing. [Duet's crossing bill](../../openwave/CUT_CURRENT.md) and its [signed record](../../openwave/echo/PAYMENT.md) answer different questions. A payment with no sign changes the first alone.

Let $D$ have $+1$ at the lower address of each contact and $-1$ at the other. The columns $c$ of $C$ are the oriented pentagons and $DC=0$. Count each inventory $U_i$ above the floor in halves. For excess load $q_i$, reserve $r_i$ in halves and signed writing $e$,

$$
U_i=r_i-6+2q_i^2+\sum_{a\ni i} e_a^2.
$$

Each endpoint carries half the writing cost. A sign moving from $i$ to $j$ sends $J=r_i-r_j+2(q_i^2-q_j^2)$ into $j$, evaluated before the move. This follows by swapping the reserves and subtracting the change in each endpoint's load and writing costs. A separate reserve transfer sends one. The inventory convention matters. The [partition comparison](../../openwave/radar/PARTITION.md) allows a redistribution proportional to $q-De$ that stays constant throughout a run. Changes alone cannot price the two signs separately.

Gradient starts another integer $F_a$ at zero on every contact. Each pair adds $Q$ times the first endpoint's change of inventory, with $Q=25$ parts to a half. For a signed face release with five inventory changes $g$, let $d$ be that ring's incidence matrix and $L=dd^t$. Add $(Q/5)d^t(5I-L)g$ on the ring. Indeed $L(5I-L)=5I-\mathbf1\mathbf1^t$ on the pentagon and $\sum g=0$. The release branch has a separate [accounting test](test_gradient.py).

Every approved face also subtracts $c\lfloor(c^t F+2)/5\rfloor$ from $F$. Thus

$$
DF=Q(U-U_{\rm opening}).
$$

At fixed inventory, each nonzero correction strictly decreases the integer $\|F\|^2$ by rounding the component along $c$ to the nearest multiple of $c$. Repeated complete approved sweeps stop with $|c^tF|\le2$ on all faces. Circulation may remain. The [extension](aligned/README.md) identifies every such obstruction at its finer resolution. These statements concern memory repair with the inventory held.

## 2a · Observer measurements and effective fields

Keep [Duet's](../../SPEC.md) proposal lottery, hands, written charges and budget. On a pair question at contact $a$, increase the price seen by the readiness instrument at $i$ by $[D_{ia}F_a]_+/Q$ halves. A proposed half of extra price multiplies every hand level's ready probability by $\exp(-1/32)$. No reserve changes hands for that price. Face questions keep the original instrument. The choice to couple work to readiness is an input.

Use the openings, two sign orientations and stopping rule in the [plan](PLAN.md). After the first change takes the sign from 0 to 6, contact 22 has $F_{22}=-25J$. The approval of face 5 gives $F_{21}=-5J$ on 5–15. The next approval on face 9 gives $F_{17}=J$ on 10–14. The empty donors cannot transfer anything. With the prepared upper hands the predicted log ratios of personal ready fractions are

$$
\log(p_5/p_{15})=kJ/5,\qquad \log(p_{14}/p_{10})=kJ/25.
$$

Here $k$ is measured separately. With an extra half at 10, homes 14 and 10 reported 255977 and 248209 ready answers in 262144 questions each. The bounds for $k$ are 0.02783 to 0.03381. A partner's wait never discards a personal answer. The question blocks are supplied and the signs stay live throughout them.

## 2b · Shared readings

All 20 homes receive the books after settlement. Use the first pair and calibration to infer $J$ on the integers from −4 to 4. Predict the second log ratio by dividing the first by five. Exact binomial bounds with tail 0.01/200 cover the 66 proportions together at confidence at least 99%. Here are the pooled results, including every failure to reach the mark in the denominators.

| Opening | Marked | First interval in halves | Integers | Second log ratio interval |
| --- | ---: | ---: | --- | ---: |
| Zero crossing work | 65/256 | −0.545 to 0.656 | 0 | −0.00167 to 0.00165 |
| One | 56/256 | 0.416 to 1.874 | 1 | −0.00047 to 0.00336 |
| Two | 81/256 | 1.276 to 2.751 | 2 | 0.00076 to 0.00382 |
| Three | 64/256 | 2.144 to 4.017 | 3, 4 | 0.00240 to 0.00589 |
| Ordinary Duet, two crossing | 64/256 | −0.767 to 0.433 | 0 | −0.00203 to 0.00132 |
| One by reserve alone | 64/64 | 0.264 to 1.591 | 1 | −0.00082 to 0.00258 |

The second bounds overlap the prediction in all 16 comparisons including separate orientations. Splitting the signs leaves additional ties. The same signed step admits disjoint first readings at zero and two. A sign alone cannot predict the clock response. The reserve comparison gives a response even without a sign.

In another 256 releases there were no inserted questions before cancellation. The [sequential reader](free.py) expands the compact archive into local lists and discards the execution order. It uses the declared opening and preceding participant reports. For upper hands with a positive incoming price it scores the next personal answer against the same instrument ignoring that price. Two ways of ordering unrelated meetings give the same result. There were 5443 ready answers out of 5646. The gain of 13.217 nats exceeds $\log 100$. In a further split, contacts with no previous transfer of their own give only 4.071 of those nats on 5158 answers, below that threshold. These scores compare predictors on Gradient histories. The ordinary Duet arm above uses fresh ordinary releases.

The experiment measures a change in work. It supplies neither the rest energy of a species nor independent evidence for a gravitational clock. The [next test](aligned/README.md) asks whether one price per home can serve different partners.

## Replay

The OPH Python extension ran from the [Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72) with the OPH root on `PYTHONPATH`. Linux and Windows gave identical bytes after decompression. The [1664 releases](records.gz) have SHA-256 `0294346c3c158ed05684d8a4f3517f36b85b360094899af2e397630d0267132a`. Replay compares the archive without overwriting it.

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_gradient.run 8
python -B -m model.candidate_laws.duet.experiments.duet_gradient.read
python -B -m model.candidate_laws.duet.experiments.duet_gradient.free
~~~
