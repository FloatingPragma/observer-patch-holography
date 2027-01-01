# Two complete reports leave one question for a third observer

**2a and 2b · bounded Level 202 · q97 · seed 1477.** On four trials, 131 and 170 can pool every payment and every report of each other through the end of the run and still miss a distinction. Observer 131 can recover it by asking whether 264 has reached credit 16. An independent local clock at either end could test whether this difference in causal history also predicts a longer wait.

[198 preparations](../returns/peer/MENU.md) · [Return paths and timing hypothesis](../returns/peer/ECHO.md) · [Native pair](../returns/peer/meet.json.gz) · [Exact replay](phase.py)

## What the observers can distinguish

Use the ordinary priority on the two-grant purchases after 18’s credit 57. Include the opening. For each reader take the signed payments in local order and, at every receipt, the latest credit heard from the other reader. The two lists exclude the preparation label, any third report and the digest of the whole network.

Match payments by ordinal on each directed contact. At 131, follow the launches from intake closes 54 and 57 to closes $p,q$ at 170. The two replies leave 170 at 43 and 46 and reach 131 at $h,k$. Four trials give **exactly the same** pair of lists, through the last entries. This includes 147 payments and 74 marks at 131, and 115 payments and 58 marks at 170. All four have $(p,h,q,k)=(43,56,45,58)$.

| Purchases | 264’s latest credit at 131[58] | First return at 131 | Second return at 131 | Inner wait at 170[45,46] |
|---|---:|---:|---:|---:|
| A/0-31 and C/0-31 | 15 | 1 | 2 | 1 |
| A/12-31 and C/12-31 | 16 | 1 | 3 | 2 |

The last three columns count rounds **if** each directed delay between matched resident intake closes repeats within that purchase. The unit $R$ is the two-way sum on contact 0–5 within that book. Prices can vary by direction, contact and purchase. They include handling. The replay eliminates the prices exactly and uses no common clock origin. The [earlier construction](../returns/chain/README.md) gives a feasible assignment.

On all 198 trials the two complete lists give 122 distinct inputs. Exactly one input, the four trials above, permits two different pairs of round counts. Even with randomization, the best expected score using just these lists on a uniformly sampled trial is **196 of 198**. On the four identical inputs it is half. The same bound holds for any fixed processing of these inputs alone.

**One extra bit suffices on this menu.** At 131’s credit 58 ask whether the latest report of 264 is at least 16. With this answer every repeated input gives the same pair of counts. No zero-bit supplement can do so. This is a retrospective lookup selected on these trials. It uses completed records and need not predict the answer before either return. The replay reconstructs the extra mark from payment ancestry. The native pair registration reads only 131 and 170 together. Combining another registration requires the same books.

## How either observer could test the prediction

An early interval on **each observer’s own clock** works across all 198 trials. Write $[i,j]_u$ for the interval between observer $u$’s two closes. Under the same directed-delay assumption the replay proves these multipliers of each local reference.

| Reader | Reference | First test | Second test |
|---|---|---|---|
| 131 | $[28,29]_{131}$ | $[54,h]_{131}=e$ references | $[57,k]_{131}=t$ references |
| 170 | $[19,20]_{170}$ | $[p,43]_{170}=e-1$ references | $[q,46]_{170}=t-1$ references |

Each reference spans one round. The possible $(e,t)$ are $(1,1),(1,2),(1,3),(2,2),(2,3)$. Coincident stops give zero. The reference intervals occur early. The proof of their lengths uses the completed network.

Take an independent phase reading $a$ in turns modulo one over the local reference. At the start and end of each test read the same freely running mode, using separate copies if a reading disturbs it. A fixed rate predicts $ma$ modulo one for a test of $m$ references. All unknown whole turns cancel because $m$ is an integer. Neither the frequencies nor the phase origins at the two readers need agree. A successful phase check alone allows other durations separated by whole cycles.

For example, the [three-level modular dial](../HAND.md#two-ways-of-advancing-the-dial) with one sector per reference gives $a=1/3$. At 131 the second return in the table should then advance two sectors or return to its starting sector. At 170 the inner wait should advance one or two sectors. This assumes the specified generator runs freely at a stable rate, with an independent calibration. The books supply **no such phase measurement**.

**Control.** Simply advancing the dial once per credit gives the right two sector changes at 131 on 2 of 198 trials, at 170 on 168 and at both on 2. At 170, counting outgoing issues instead gives both waits correctly on 64. That counter distinguishes C/12-50 from C/14-50 but fails on the four identical records as a group. These controls test a joint reading of the dial and directed delays. The registered credit counts themselves are exact.

### Error budgets

Let $\epsilon$ bound reference phase error and $\eta$ the test phase error including drift, in turns. For two hypotheses $m,n$ their allowed arcs are disjoint precisely when

$$
(m+n)\epsilon+2\eta < \|(m-n)a\|_{\mathbb R/\mathbb Z},
$$

where the right side is distance to the nearest whole turn. The centers are $ma,na$ and the radii are $m\epsilon+\eta,n\epsilon+\eta$. At $a=1/3$ the sharp conditions for separating all three second-test possibilities are $5\epsilon+2\eta<1/3$ at 131 and $3\epsilon+2\eta<1/3$ at 170. This is a bound for resolved phase readings with bounded errors. A single noisy quantum outcome need not resolve a phase. If the duration multipliers themselves can vary, an unknown number of full turns amplifies that variation. A frequency bound or other calibration is then needed.

**Check on the original windows.** For C/12-50 and C/14-50 the [earlier comparison](../returns/peer/ECHO.md#what-the-later-exchange-forgets) used $[24,28]$ and $[57,58]$ at 131, and $[19,20]$ and $[45,46]$ at 170. Both recorded credit advances at each reader are one sector modulo three. If the later duration is $m/n$ of the earlier in lowest terms, a free phase must satisfy $nB=mA$ modulo one. The least possible maximum error from $A=B=1/3$ is $\|(n-m)/3\|_{\mathbb R/\mathbb Z}/(n+m)$. The triangle inequality gives the lower bound and the replay exhibits rates attaining it. At 131 this gives $1/21$ and $1/9$ turn for ratios $3/4$ and $1/2$. At 170 it gives $1/9$ and zero for ratios 2 and 1.

Run `python3 -IBS phase.py` here. The bit identifies a conditional timing prediction. Separating time in flight from time spent waiting and testing a physical clock remain open.
