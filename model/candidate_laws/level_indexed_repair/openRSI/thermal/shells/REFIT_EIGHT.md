# No period survives a free refit of the sixteen prices

**2b · bounded Level 202 opening 1486.** Observer 40 counts 150 receipts per purchase on row 1 and 153 on the [eighth preparation](TRANSFER_EIGHT.md). Retain the [seven square-root periods](SIX_BITS.md) and the same local inputs to the price tables. Even if **all sixteen prices** are free to change, one set of recorded orders requires the eighth period at 40 to be **below 0.996908** in row 1 units, while another requires **above 1.01608**. Thus even abandoning the square-root target on the eighth preparation cannot save this clock comparison.

[Eight signed books per preparation](six_cuts.json.gz) · [Exact replay](refit_eight.py) · [Test without the clearance order for fixed numerical tables](TRANSFER_EIGHT.md)

[One more case](ONE_MORE_PRICE.md) suffices on these eight. The exclusion below survives errors of [184 millionths](#how-much-can-the-first-seven-periods-move) in the other normalized periods.

## Which periods are compared?

Use [rows 1 to 7](SEVEN_PLAN.md) and the same eighth preparation as in the [transfer test](TRANSFER_EIGHT.md), command, route and shift zero, thresholds 113 and 118. Keep priorities separate. Measure a period from the first receipt of one purchase to the first of the next at the same station. The records give the types of all the intervening gaps. Their durations are hypotheses.

At 19 give each ending phase modulo three a fixed positive price $a_0,a_1,a_2$. All eight preparations have 198 receipts per purchase. Set $66(a_0+a_1+a_2)=1$. For 40 use the twelve pairs of ending phase and preceding two bits, followed by a thirteenth slot for phase one with preceding word 010111. Keep the [initial memory and updates](SIX_BITS.md#a-local-construction). Give the thirteen slots any fixed positive prices $b$, in phase order and within each phase binary order. Write $P_r$ for the vector of slot counts from the gap ending at receipt 2 through the gap ending at $R+1$ on row r with R receipts per purchase. The slot sequence repeats on the archive.

Put $y=\sqrt{147/150}$ and $z=\sqrt{144/150}$. Keep the periods $P_r\cdot b$ on the seven equal respectively to $1,y,y,z,z,z,z$. Leave $x=P_8\cdot b$ free. Translate 19's intervals into 40's units by multiplying by the corresponding period on each preparation. This assumes the two periods on a given preparation represent the same span in a stationary comparison. Allow arbitrary additive origins on each row.

## An upper bound from eight comparisons

Let $A_i,B_j$ be the translated dates of receipts at 19 and 40. In each triple $(i,j,w)$ the records require $w(B_j-A_i)\lt 0$.

| Row | Triples |
|---|---|
| 1 | $(84,52,53), (198,151,-53)$ |
| 6 | $(9,7,16), (168,130,27), (62,36,-43)$ |
| 8 | $(167,139,34), (83,58,-1), (198,154,-33)$ |

For positive weights 19 reports the indicated count from 40. For negative weights 40 reports the count from 19, except in the two triples starting with 198. There the [registered clearance](ONE_BOUNDARY.md) places the last receipt at 19 before the next purchase opens at 40. This extra order is essential to the argument.

Let S be the sum of the eight negative terms. Each row's weights sum to zero, cancelling the independent origins. Counting ending phases in the prefixes from receipt 2 gives the contribution from 19

```math
[2014(1,1,1)-z(700,657,657)+x(335,302,302)]\cdot a .
```

Counting the slots at 40 in the same way gives the contribution

```math
[27P_2-79P_4+25P_7+P_8+(2,6,0,0,1,1,49,0,0,0,8,0,0)]\cdot b \ \ge\ 27y-54z+x .
```

Since $66\sum a_i=1$, the strict inequality $S\lt 0$ requires at least one of

```math
2014+1782y-4264z+401x<0,\qquad 2014+1782y-4221z+368x<0 .
```

Using $y\gt 0.989949493$ and $z\lt 0.979795898$ gives $x\lt 0.996908$ in either case.

## A conflicting lower bound

Use the same conventions for a second sum of negative terms. The same two clearances are used.

| Row | Triples |
|---|---|
| 1 | $(84,52,8), (198,151,-8)$ |
| 5 | $(194,142,12), (38,24,-12)$ |
| 6 | $(9,7,10), (32,21,-9), (44,27,-1)$ |
| 8 | $(167,139,14), (83,58,-2), (198,154,-12)$ |

Again offsets cancel. This time 19 contributes

```math
[304(1,1,1)-z(550,540,540)+x(76,64,64)]\cdot a .
```

The contribution of 40 is

```math
[53P_2-103P_4+54P_7-2P_8+(0,2,0,1,0,0,25,0,0,1,2,0,0)]\cdot b \ \ge\ 53y-49z-2x .
```

Negativity now requires at least one of

```math
304+3498y-3784z-56x<0,\qquad 304+3498y-3774z-68x<0 .
```

The same rational bounds give $x\gt 1.01608$ in either case, contradicting the upper bound. The records alone exclude transfer under these hypotheses. They supply no independent duration. A table assigning separate prices to other six-bit words, another period comparison or omission of the registered stops changes the question.

Run **python3 -IBS refit_eight.py** beside **transfer_eight.py**.

## How much can the first seven periods move?

Keep the first period as unit. Let each of the other six at 40 differ from its proposed value by at most e in those units, using the changed period also for the stationary conversion on its own row. There is still no eighth period at $e=0.000184$.

To check, retain $s=66a_0$ between zero and one. The other two phases together have weight $1-s$. The first sum requires

```math
U(s)+(368+33s)x<0 ,
```

where U interpolates linearly from $2014+1782y-4221z-9303e$ to $2014+1782y-4264z-9346e$. The second requires

```math
V(s)-(68-12s)x<0 ,
```

where V interpolates from $304+3498y-3774z-14568e$ to $304+3498y-3784z-14558e$. The error coefficients are sums of absolute values before identifying periods on different rows. For the second sum the separate contributions on 19 from rows 5 and 6 have coefficients $(-624,-624,-624)$ and $(74,84,84)$.

Eliminate x with the positive multipliers $68-12s$ and $368+33s$ respectively. The resulting quadratic must be negative. But the [rational replay](refit_eight.py) bounds its coefficients in the basis $(1-s)^2,2s(1-s),s^2$ strictly above 4, 21 and 220, respectively. Thus at least one of the earlier normalized periods must miss by more than **184 millionths** if all the orders and the stated price rule are kept.
