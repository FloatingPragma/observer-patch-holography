# An initially vacant observer detects the order of two interior payments

On the bounded Level 202 opening, station 25 gets two receipts. Pay station 0 **after** its neighbour 5, and 25 receives first from 12, then from 10. Pay 0 **before** 5, and 25 receives first from 10, then from 12. These are 25's own receipt-clock readings 1 and 2. Station 25 received neither grant and carried no label. It began vacant, three contacts away from 0, outside the two layers supplied with resident stock. Every directed payment total, final stock and next door agrees between the two orders. This is seed 2031 after one prior funding at 0. [Registered protocol](PLAN.md) · [Native signed books and station addresses](books.json.gz)

**A held control reverses the sign.** Change only the initial hand seed from 2031 to 2035 and keep the same boundary rule. On the latter opening, after two prior grants, station 29 sees 14 then 16 when 0 is paid late, or 16 then 14 when 0 is paid early. In each case the two full depth-three journal distributions have total variation 1/6 across the six equally weighted preparations. At depth two, the two journal distributions coincide. Relative order can become visible where payments from different senders first meet.

| Bounded Level 202, two occupied layers | Seed 2031 | Seed 2035 |
|---|---:|---:|
| Slope of the interior joint record entropy | $(\ln 2)/2$ | $(\ln 2)/2$ |
| Slope of the full depth-three boundary record entropy | $(\ln 2)/6$ | $(\ln 2)/6$ |
| Slope of the boundary's mean signed receipt-pair count | $-1/3$ | $+1/3$ |

Here a slope varies the independent probability $q$ of paying 0 early, at $q=1/3$. Entropy is measured in nats. The interior register pairs 0's earlier issue count with 5's first door after its own grant. Its two marginal distributions agree between orders for both seeds in the table. On the boundary, each observer scores an ordered pair of receipts from distinct doors as +1 for the next cyclic door and −1 for the previous one. The shell sums these local scores. The same signed instrument responds in opposite directions to identical interior entropy slopes. A single constant signed conversion from that reading to the interior entropy contrast fails this control.

### Where the distinction reaches

The screen doors, absorbers and receiver priorities remain those of the original law. Only the initial stocking radius, seed, number of preparatory grants and order of the two test payments vary. Each row below represents 108 matched comparisons (18 seeds times six preparation prefixes). The counts are numbers of comparisons in which the entire ordered collection of shell notebooks changed. The observers use their own complete local words from the start of the preparation. There is no transaction separator or cross-station clock in the detector.

| Opening | Initial occupied radius | Depth two | Depth three | Depth four or farther |
|---|---:|---:|---:|---:|
| Level 2 | 1 | 0 | 0 | 0 |
| Bounded Level 202 | 1 | 0 | 0 | 0 |
| Level 2 | 2 | 1 | 1 | 0 |
| Bounded Level 202 | 2 | 1 | 6 | 0 |
| Level 2 | 3 | 11 | 3 | 0 |
| Bounded Level 202 | 3 | 12 | 6 | 0 |

The initial Level 2 panel at seed 1477 and stocking radius three changes the depth-three record in two of six preparations. Its mean signed count has zero slope because the two responses cancel. On every one-layer preparation, across both levels and all 18 seeds, the interior entropy slope is positive while every enrolled exterior journal is invariant. Thus an exterior signal is possible on the unmodified graph and depends on the amount of resident stock. The tested records support neither a universal entropy–area gain nor a proper-area or excess-gravity measurement. Depth here counts reciprocal working contacts.

**Exact calculation.** If $m$ of six distinct earlier issue counts at 0 split the neighbour's first door, the joint interior entropy slope is $(m/6)\ln2$. The six source preparations are funded prefixes; uniform sampling of them is supplied. For a full outer record $e$, let $a_e,b_e$ count its occurrence among the six late and six early exposures. Then $\exp(6H'_E)=\prod_e(2a_e+b_e)^{a_e-b_e}$ at $q=1/3$. The checker evaluates this ratio exactly, verifies each paid transfer at both working ends, unrolls the mobile unit until it reaches a vacancy or drain, and checks the two final working configurations. It also checks all directed counts before comparing the order-sensitive readings. A shell record encodes all its ordinary locals' clocks, senders and ticket ordinals within a fixed panel. Proper time calibration and distances do not enter this receipt-order test.

Run `python3 -IBS read.py` for all 648 matched exposures, or `python3 -IBS read.py 202 2031 2` for the named local receipts and exact slopes. In the simulation environment `python3 -IB acquire.py` reproduces the archive byte for byte. [Native acquisition](acquire.py) · [Independent reader](read.py)
