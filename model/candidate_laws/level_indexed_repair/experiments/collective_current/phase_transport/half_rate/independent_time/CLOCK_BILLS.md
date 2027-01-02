# Three buyers predict a fourth observer’s clock and work

**2a · OW-03 and OW-30 · Level-indexed repair v0.1.** Three buyers each quote two prices. From those six numbers the observers can predict the next five prices at 65180 and how many jobs it will do on each occasion. **All 445 predictions on 89 further openings passed.** The slower response appears in only five of the original seven. Its measured price pattern splits into two components with an exact two-to-one ratio of squared amplitudes and a two-to-one ratio of sampled frequencies. A harmonic of one wave explains both components.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=price-rotation) · [Clock comparison](MIDPOINT.md) · [Reader and acquisition](clock_bills.py) · [First bills](clock_bills.json.gz) · [Further dates](clock_follow.json.gz) · [Other openings](clock_remaining.json.gz)

## What was purchased?

Use the [passive releases](PASSIVE.md). After preparation the system settles freely. At U (65180) interleave the payments from P (65157) and S (65171), numbering each payer from one. Stop a **copy** after the entire intake containing a chosen mark. On it seven buyers each order twelve jobs, in the [earlier purchase order](../../orbit_work/README.md). Supply one grant only after a refused job and retry. The price is the number of grants needed. Match every issue with the recipient's signed entry. The clock on the original receives no further instruction. A laboratory copy stopped by U's book does not assign U's time to another observer.

All 1,468 purchases were repeated at the resulting holdings and doors. Every repeat cost 28, the number of payments out of the region. A control supplying U one extra grant before the first bid always lowered the bid total by exactly one without changing any purchased entries. In the first panel the 84 jobs cost **50** across all seven buyers on each of 336 copies. The seven final holdings total 35. The measured opening total at the cut is therefore $35+28-50=13$, including seven residents.

## Two measurements suffice, one can fail

At $S_3$ launches 1 and 2 give the same seven prices. Only three other stations have to send their quotes to predict what U will do. The columns below give just those quotes in order 65176, 65166, 65178. Opening numbers start at zero.

| Launch | $S_3$ | $P_4$ | Predicted prices at U from $S_4$ to $S_6$ |
|---|---|---|---|
| 1 | 7, 6, 3 | 5, 7, 3 | 11, 10, 10, 11, 11 |
| 2 | 7, 6, 3 | 6, 7, 2 | 10, 11, 10, 11, 10 |

These quotes predict a later reading on U’s clock. The lab uses U’s receipts to select the copies. The predictor gets neither the clock origin nor U’s own prices. If U would pay 10, the untouched U issues twice after that intake. If it would pay 11, it issues once. We check those counts directly in the undisturbed book. The pooling can be retrospective. The experiment does not require a quote to arrive before a later issue.

**Finite reason.** In the [exterior inference](RIM.md), ten boundary comparisons leave 42 possible continuations. Under the repeating exterior input all are on cycles after two more comparisons. At each of the four marks of the cycle, any buyer has at most three units available before the purchase. Each earlier buyer pays it four times if adjacent. Subtract those four-unit blocks and the available units from twelve to predict its price. This gives the following prices in purchase order.

| Buyer | 65180 | 65183 | 65176 | 65165 | 65166 | 65163 | 65178 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Fixed part of price before subtracting available units | 12 | 8 | 8 | 8 | 8 | 8 | 4 |

The second, fourth and sixth buyers have zero immediately available units at these cuts. Counting all cyclic origins gives **14 distinct four-mark sequences** of the four varying prices. There are just twelve different single snapshots. The exact enumeration in the reader shows that any three of the four varying buyers, observed twice in succession, separate all fourteen sequences. No two separate all fourteen, even given a whole period. This minimum concerns predicting the entire sequence with the origin hidden.

The first seven launches supplied 35 checks. Before the new purchases on the remaining 89, we fixed the three readers, the two dates and the five subsequent tests. On the first Level 202 patch with ordinary priority, every one of those **445** predicted four-price lists and U’s corresponding issue counts agrees. These are fresh bids on previously studied histories. All 89 have two-mark price patterns on this interval. The five four-mark patterns were in the first group.

## A two-frequency fit from actual bids

Keep the four varying buyers, in table order. Subtract their mean prices $(10.5,6.5,6.5,2.5)$ measured at $P_3,S_3$ on control 0. Call the result $q$. At $P_3$ take the half-sum $F$ and half-difference $X$ of releases 1 and 54. Take $Y$ from control 0 at $P_3$. In grants,

$$
F=(0,-1,1,0),\qquad
X=(-1,1,1,-1)/2,\qquad
Y=(-1,-1,1,1)/2.
$$

With $j=0$ at $P_3$ and one step per interleaved mark, the prediction is

$$
q_j=(-1)^j F+\sigma\left[X\cos(\pi j/2)+Y\sin(\pi j/2)\right].
$$

Use $\sigma=+1$ for 1 and 12 and $-1$ for 54, 71 and 84. Controls 0 and 5 instead alternate the sign of $Y$ and $X$ respectively. The release numbers label the preparations. The three-buyer test above infers the behavior without those labels.

The two directions $X,Y$ are orthogonal and both have squared length one. Thus the rotating component has constant squared length one. The alternating component has squared length two. The slow and fast components can be read on **one** four-price list once the directions are calibrated. Write $q=(a,b,c,d)=xX+yY+zF$. Then $x=-a-d$, $y=-a+d$, $z=a+c$. For instance the first two lists for launch 1 give $(x,y,z)=(1,0,1)$ then $(0,1,-1)$. Flipping the launch reverses $x,y$ together and leaves $z$ alone.

**What one calibration predicts.** On the [midpoint assumptions](MIDPOINT.md) two consecutive marks are separated by the same interval $\Delta$ within each slow release. Choose the lowest positive frequencies consistent with the samples. One factor of $1/(4\Delta)$ cycles per unit of squared price, calibrated on the rotating component, predicts $1/(2\Delta)$ for the alternating one. This fit was found on the first purchases. We then held out dates and a whole sphere, keeping the same vectors and signs.

| Purchase window | Exact seven-price lists | Where it missed |
|---|---:|---|
| Bounded Level 202, $P_3$ through $S_8$ | 336/336 | Development data |
| Both Level 202 mountings, marks 1, 2, 9 and 10 of each payer | 220/224 | First P on control 5, both priorities on both mountings |
| Complete Level 5, $P_3$ through $S_6$ | 98/112 | Every $S_6$ |
| Later comparison, pair 12 on Level 202 and pair 8 on Level 5 | 0/84 | Every list |

The late test deliberately extended the fit beyond the early window. Level 5 uses the corresponding buyers starting at 2034. An individual detector can keep its rhythm past a failure of the full spatial prediction. The later timing coincidences still constrain the earlier marks if the directed delays persist.

## What would turn this into an energy measurement?

The complex reading $w=x+iy$ advances by a factor of $i$ per mark, and $z$ changes sign. These two updates preserve the amplitudes. On every fitted slow release, **$z=w^2$**. A single phase with a second harmonic therefore explains the apparent second frequency. A measurement that changes $z$ at fixed $w$ on this preparation would separate the two accounts. Sampling also leaves continuous frequencies separated by whole turns per mark unresolved.

The work control is decisive for OW-03. The total stays 50, while any fixed weighted sum of the seven prices has the same four-mark mean on the fitted fast and slow releases. Even the quadratic conversion fails across all the compatible price patterns. The five short patterns in the finite enumeration alternate every mark with squared lengths **1, 3 or 5** in the same units. The alternating component on the two long patterns has squared length 2. There is no universal price-square standard here. To use the relation $\hbar\omega=E_0$, the observers still need an independent rest-energy reading on the oscillating excitation and a physical conversion between time and action. No spatial wave number has been calibrated for OW-30.

Run `python3 -IBS clock_bills.py` here. With simulator dependencies, `python3 -IB clock_bills.py --native` repeats all three purchase archives against the full original free records.
