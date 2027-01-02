# Can 22 choose whether W repeats its earlier answer?

**2a and 2b · Whole Level 0 opening 5007 · live feedback.** Yes, on the 96 programs below, with 22 registered to journal marks from 11 and a laboratory that can admit one unit at 22. **Two successive marks in 22's own journal expose which grant is needed.** The laboratory reads the journal before choosing the grant. W later checks the requested relation on its own receipts.

[Native replay](dual.py) · [Fixed-grant comparison](FRONT.md) · [Reference records](front.json.gz) · [The shortest recent history](FRESH.md) · [Clock rule](../../../../../SPEC.md)

## Which observers and which clocks?

Keep the original worker names. W is worker 35. Count receipts R, issues and signed entries separately on each book from the joint release. A receipt is alone if it has an issue on each side in that book. Set $X$ and $Y$ to one for a lone receipt at W's R$(45+6k)$ and R$(89+6k)$ respectively, zero for company. Ask for either $Y=X$ or $Y=1-X$.

Use $k$ in $\{0,1,4\}$. After initial clearance give one at 25 and one at 3, clearing each. Release $96+6k$ each at 0 and 1 together. Give W three after R$(t+6k)$, with $t=39$ or 40. Give donors 0 and 1 their respective bits $a,b$ after their own issue $300+21k$. The remaining choice is whether to give one at 22 after the intake containing payment $31+2k$ from W to 22. Count that payment on the directed link. No later grant is allowed.

The [native journal](../../../../../engine.py) saves the latest peer credit on each receipt of a registered reader. Here **22 reads 11**. Keep 11 as Bea and make 22 Ada by swapping the compact positions of homes 0 and 11, including both lanes. Worker 22 occupies the first lane of home 11. Worker 11 is a different address. Reindex the prepared opening in place of drawing new hands. Preserve names, ports, priorities, labels, holdings and every grant address. The code checks the address correspondence and the signed books. This changes which two clocks the receipts document. The [reading at W](FRONT.md) and the reading here use separate registrations.

## The choice on 22's own book

Let $n$ count receipts from W at the choice. Use offset $d=9(n-31)=18k$. All entry numbers are one-based. The direction and the two marks below come directly from the journal up to the choice. The right column gives what the native replays verify afterwards.

| Entry at 22 | Reading | Relation on the tested programs |
|---|---|---|
| $118+d$ | One for a receipt, zero for an issue | $X$ |
| $261+d$ | Latest credit of 11 on a receipt from 21 | $316+15k$ |
| $263+d$ | Latest credit of 11 on a receipt from 13 | $319+15k+a$ |

The last mark persists both at the specified payment from W and at the end of its intake, entry $266+d$. The order of W's and 21's receipts in that intake reverses with priority. There is no need to interrupt it.

Write $x$ for the direction bit, $z$ for the increase in the mark minus three and $i$ for the request to invert. Give $c=x\mathbin{\oplus}z\mathbin{\oplus}i$ at 22, where $\oplus$ is exclusive or. The decision uses no donor input, remote book, hidden clock array or completed trial. Even the storage for a positive final grant is reserved only after choosing it.

At equal weights for the two pulse times and two donor settings, X and a are fair and independent. Both feedback laws therefore have exactly the same pair frequencies for every pair among X, a and c. For repeat, the probability of two singleton answers is one half. For invert it is zero. This realizes the [two extremes](FRONT.md#which-records-bound-a-natural-return) with the choice made locally. Here 22 reads the donor through 11. The W registration in the fixed-grant experiment is separate.

## Observations and control

| Request | W records $(X,Y)=(0,0)$ | $(0,1)$ | $(1,0)$ | $(1,1)$ |
|---|---:|---:|---:|---:|
| Repeat | 24 | 0 | 0 | 24 |
| Invert | 0 | 24 | 24 | 0 |

The [fixed-grant trials](FRONT.md) give $Y=a\oplus c$. Here $x=X$ and $z=a$, so the local choice gives the requested $Y$. As a direct check, W scores both receipts after each run. The 96 choices cover every fixed-grant program once. For each, all 38 compact books match through preparation and release to clearance. Both intake priorities are included. Reversing traversal among independent workers reproduces the readings and books.

**Remove the peer mark.** Hold the request, preparation, priority and other inputs fixed and vary $a$. On all 48 pairs every field of 22's journal through the choice agrees once the peer credit is omitted. With the peer credit included, the first difference is entry $263+d$. The two required grants are opposite. Thus no deterministic rule using the reduced journal and the same request can succeed on both arms.

This is a retrospective, finite test of a supplied feedback policy and a changed clock registration. The repair rule by itself supplies neither the request nor the final grant. The result concerns these inputs and these local receipt counts. Inferring equal elapsed durations or the behavior of a different funding policy requires further evidence.

Run **python3 -IB dual.py** here with the native dependencies. The script finishes the feedback runs before opening the fixed-grant archive.
