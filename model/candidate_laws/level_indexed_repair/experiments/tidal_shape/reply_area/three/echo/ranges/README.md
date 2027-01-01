# How many ticks until a distant choice changes my book?

**2a and 2b · OPH-09 and OW-27.** Observer 8 pays into a line of workers. A choice at the far end changes what comes back. Two purchases tell the observers the earliest possible date of the change on 8’s payer clock. A second experiment with five small prompts distinguishes a three-mark answer from a twelve-mark answer even when the endpoint work responses agree.

[First prediction](PLAN.md) · [Paired records](books.json.gz) · [Five-prompt prediction](PULSES.md) · [New trials](pulses.json.gz) · [Reader](read.py)

## What P can measure

P is observer 8. Its payer S is 49 on Level 2 and 19 on bounded Level 202. The far terminal is T. The apparatus has one resident per worker and only S has extra units in the signal trial. P pays into the line on its first issue. P and the intermediate workers start with their next doors aimed down the line. Compare a copy where T pays back first with one where its first payment goes to collection. T receives nothing until a payment reaches it.

P counts receipts from S. Date each incoming payment from the line through the close of its intake, counting all consecutive receipts together. Subtract the reading on the first dispatch. On each copy P reads the reply count at each date. **The test is the first different count.** There is no assignment of a hidden particle to one of two simultaneous receipts. The reader checks exactly one payer receipt per intake up to the difference. The 300-unit excess at S guarantees payment on every one of its first 100 services. P has only the payer and the first worker as paying neighbours. Each can pay at most once per intake, so P clears each intake on its next service.

Each successive contact changes lane. For the first change at T to matter to P, there must be a chain of payments reaching T and a chain of changed outcomes back to P. A payment cannot affect another worker’s issues until that worker next serves. With $s$ contacts to T these two crossings require at least $2s$ successive lane changes, or $s$ of P’s payer marks while the supply holds. This is a prediction in receipts on this preparation. It depends on the alternating service rule. An untimed causal order alone would give no such number.

## Two purchases before timing

Assume a passive reciprocal tree with at most 6,452 workers. Each has three cyclic doors, with unused destinations paying the collector. On two independent copies put $B=65,537$ extra units at P or T, respectively. Use seed 1477 with its original door settings and let each copy clear. Give the reader four integers, the total issues at P and T for each purchase. The station labels, internal books, path, opening doors and any test of complete turns are withheld from this calculation.

Write $W$ for working adjacency and $G$ for the terminal block of $H=(3I-W)^{-1}$. Define

$$D=-1/(G^{-1})_{PT}=\frac{G_{PP}G_{TT}}{G_{PT}}-G_{PT}.$$

The [side branch calculation](../hidden/README.md) eliminates each off-path branch with return fraction $r=1/(3-r_1-r_2)$, starting at zero for outlets. Thus $0\le r<1/2$. The relay diagonal after elimination is $3-r$. For $s-1$ relays, $D$ is the path determinant with these diagonals and off-diagonals $-1$. Endpoint loads cancel. Increasing one diagonal increases the determinant since its cofactor is a product of positive path determinants. With constant diagonal $d$ these obey $Q_0=1,Q_1=d,Q_j=dQ_{j-1}-Q_{j-2}$. Taking $d=5/2$ and $3$ bounds every possible hidden branch configuration. The next lower bound is $Q_4(5/2)=341/16$ and the bounds keep increasing.

### How much can a partial turn cost?

Let $t_i$ be issues divided by three. Payments on one door differ from $t_i$ by at most $2/3$. Thus $(3I-W)t=B e_{\rm buyer}+\epsilon$ with $|\epsilon_i|\le2$ since there are at most three paying neighbours. On the tree $H_{ii}\le 2/3$ by eliminating all branches at $i$. Moving outward in that column multiplies by a branch return fraction below $1/2$ per contact. By symmetry the same bound holds in the row. At distance $k\ge1$ there are at most $3\cdot2^{k-1}$ workers, giving at most one in row sum per shell. Beyond twelve contacts the remaining total is bounded by $6452(2/3)2^{-13}$. The full row sum is below 14. Hence **each measured count divided by $3B$ is within $28/B$ of the corresponding entry of $G$**. No assumption of a completed turn or a favourable initial phase is needed.

Intersect both estimates of the cross entry and substitute the extremes into $D$, which increases with the self entries and decreases with the positive cross entry. We get these outward bounds across the two sets of experiments.

| Contacts inferred | Allowed $D$ on any such tree | Enclosure from the purchases | First change on principal setting |
|---|---|---|---|
| 1 | 1 | 0.993–1.007 | 1 mark |
| 2 | $(2.5,3]$ | 2.969–3.031 | 2 marks |
| 3 | $(5.25,8]$ | 7.821–8.186 | 3 marks |
| 4 | $(10.625,21]$ | 17.180–18.898 | 4 marks |

On the fourth path the return and a second payment from P reach the first relay together. The relay spends two credits in the returning copy and one in the control. That extra issue produces the contrast. Discarding mixed intakes would remove this test.

The alternate three-contact path takes **12 marks**. This was a test for a delay or loss of the contrast. We found its precise date by inspection. The two paths connect the same P and T (165 on Level 2 or 23 on bounded 202). Their ideal $G$ matrices agree by the symmetry of the two bare lines with the same payer. Even the finite bounds exclude a passive attachment at either relay. A nonempty side would return at least $1/3$, lowering the three-contact upper bound to $3(3-1/3)-1=7$.

## Which reading predicts the extra delay?

Keep P, the two relays A and X and T aimed as in the outlet control. On a separate copy without surplus at S buy single units at P, allowing clearance each time. For each of P’s first five payments toward A, record a bit saying whether a payment came back from A during the same grant. A return cannot launch another question in that grant. P must spend through its outlet before it can pay A again.

Both relays pay forward first. Label the next door **back** or **outlet**. Initially A pays X, X pays T and T pays collection. Question two tells P whether A’s second door pays back. A next pays X on question four. If X now pays back then A spends one extra credit. With A’s second door back, that extra credit gives an immediate reply on question four. With A’s second door an outlet, the extra credit uses the outlet and brings the next reply forward to question five. Thus two bits within the five determine both orders. The detector reads P alone.

| P’s five replies | A’s second | X’s second | First different P reading | Comparisons |
|---|---|---|---:|---:|
| 01010 | Back | Back | 3 | 8 |
| 00101 | Outlet | Back | 4 | 8 |
| 01001 | Back | Outlet | 10 | 8 |
| 00100 | Outlet | Outlet | 12 | 8 |

Here is the timing calculation in elapsed S marks, with P’s launch at zero. The first potential difference reaches X on its second issue. If that door goes back, A can respond and P hears it at 3. If A uses its outlet instead, the next P payment into the line at 3 gets a reply only on the returning copy, heard at 4.

If X’s second door pays the collector, the first difference there leaves X one issue ahead without immediately changing A’s book. Both copies then give P its first reply on the same question, the second if A pays back early and the third otherwise. That common reply advances P’s next turn by one receipt. P sends its fourth question at mark 8 instead of 9. Only in the returning copy does X now pay A. If A pays back first, P hears the difference at 10. Otherwise A spends through its outlet, then answers the fifth question at mark 11, reaching P at 12.

All 32 predictions match on both levels and priorities. Eight timing comparisons reuse the first experiment. The other 24 were held back until the five-prompt rule was written. These are deterministic tests across chosen settings. The initial forward doors, the payer, tree class and the intervention are supplied. The elapsed difference of nine marks between the two paths includes a change in which subsequent payment reaches P. This resolves an effect of relay handling independently of the static distance. It supplies neither a clock inside a single handling step nor gravitational time dilation.

Run `python3 -IBS read.py` to check every signed word and the predictions. Run `python3 -IB acquire.py` and `python3 -IB pulses.py` in the repository environment to repeat both service traversals.
