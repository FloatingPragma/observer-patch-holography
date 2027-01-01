# Does one history force a positive clock correction?

**2b · bounded Level 202 · q97 · seed 1477.** Within the two-pulse model below, adding six units at observer 100 forces a positive correction on one history. The observers can choose fresh rates and origins for every run. With one through five extra units a zero correction is still possible. [Replay](check.py) · [Records](questions.json.gz) · [Active timing test](README.md)

## A comparison in one run

Use opening B after 18's credit 57, 13 units per [buyer](README.md#a-question-and-a-reply), one moved from 46 to 14 and one extra at 71. Grant $n$ more units to 100 at its own credit 182, signed entry 285 after the cut. In three separate controls replace that last grant by 9 at 135's credit 119, 12 at 174's credit 88 or 32 at 50's credit 236.

In each run count $A_i$ at 131 from 170, $B_j$ at 170 from 135, and the length $N$ of the signed prefix of 135 reaching each pulse. Impose only the recorded strict order on the two pulse trains. Consider dates

$$
t(A_i)=O+(i-1)P+f(N(A_i)),\qquad
t(B_j)=jQ+f(N(B_j)).
$$

Here $P,Q>0$ are constant local increments within this run. The offset $O$ and the common function $f$ are free. The argument allows $f$ to depend on the entire reached word at 135 since its prefixes are nested. Other inputs or variable local increments would require a new test.

All twelve runs have $A_{28}\prec B_{33}$ with lengths 194 and 196. Write $G=f(196)-f(194)$. Each $B_j\prec A_i$ at equal length gives

$$
O>jQ-(i-1)P,\qquad G>(28-i)P+(j-33)Q.
$$

At six units the matched pairs $(i,j)=(17,21),(32,38)$ have lengths 124 and 226. They give $G>11P-12Q$ and $G>-4P+5Q$. Weight these inequalities by 4 and 11. The unknown increment at 131 cancels, leaving **$15G>7Q$**. No cross-run stability of the rates or relative origin is needed.

| Extra grant | Two pairs $(i,j)$ | Limiting $P/Q$ | Sharp infimum of $G/Q$ |
|---|---|---:|---:|
| 6 at 100 | (17,21), (32,38) | 17/15 | 7/15 |
| 7 at 100 | (17,21), (31,37) | 8/7 | 4/7 |
| 12 at 100 | (10,13), (33,40) | 27/23 | 26/23 |
| 15 at 100 | (10,13), (32,39) | 13/11 | 14/11 |
| 9 at 135 | (5,7), (31,39) | 16/13 | 30/13 |
| 12 at 174 | (17,21), (31,37) | 8/7 | 4/7 |
| 32 at 50 | (10,13), (37,44) | 31/27 | 2/3 |

At each listed ratio the two affine bounds meet with opposite slopes. To check sharpness set $Q=1$ and take the largest lower bound on $O$ from all equal-length predecessors. Give every entry of 135 price 1000 except entries 195 and 196, priced at zero and the listed infimum respectively. The replay checks all pulse comparisons weakly at this endpoint, then strictly after increasing $O$ by 1/200 and $G$ by 1/100. Interpolation approaches the endpoint arbitrarily closely. For grants 1 and 2 the replay uses $P/Q=1$, and for 3 through 5 it uses $15/14$. All five admit strict dates with $G=0$.

The prediction from 12 units that $B_{37}\prec A_{31}$ at equal length 220 held at 15. The bounds were calculated after measurement. This finite comparison gives a necessary contribution to the proposed dates. It does not calibrate duration or show what happens at untested grant amounts.

## Adding the signed dates at 135

The [previous assignment](../BALANCE.md#one-clock-rule-across-all-78-settings) uses $P=46,Q=40$, a common $O$ and $f(n)=Cn$. At signed entry $n$ of 135 let $j$ count its issues to 170 through that entry. Give the entry date $f(n)+40j-1$ on such an issue, and $f(n)+40j+K$ otherwise. The issue gap of one is supplied. Only the order along records and matching payments is measured.

* With 12 extra at 100, $A_{30}$ at length 204 precedes 135's entry 205 after 34 issues to 170. Hence $O-K<26+C$.
* On the [late inquiry](README.md#how-far-does-the-comparison-transfer) with buyers 46 and 71, 135's entry 192 precedes $A_{27}$ at length 192 after 32 such issues. Hence $O-K>84$.

Together they require **$C>58$** for the common assignment. The old price 26 fails. The replay checks weak order at $(C,O,K)=(58,180,96)$ and strict order at $(60,181,96)$ across the 78 previous settings, the 120 inquiry settings and the 90 early settings, with overlaps as described in the [protocol](README.md#reproduction). Strictness for every intermediate price follows by interpolation. Raising the price above 60 preserves order since reached lengths never decrease along a causal path. Thus 58 is a sharp lower limit in this family. Each comparison uses only the last reached stop on each ordered chain. Intermediate undated entries can be inserted in causal order.

## Controls on what is charged

* Charging 26 only for issues to 100 or 170 on books whose second entry pays 170 fails on the early and late 27 and 31 inquiries. $B_{25}\prec A_{20}$ at equal length 146 requires $O>126$. But $A_{33}\prec B_{39}$ at lengths 228 and 230 crosses only one charged issue, requiring $O<114$. Even a fresh offset fails at these rates.
* On books whose second entry pays 170, skip only charges 195 and 196. Add half a unit at 135's own nonissue entry 196 on those books to separate consecutive nonissues. This passes the first 78 and 120 settings at the same two endpoints. Among the 90 early settings it fails on buyer 44. Entry 194 receives from 170 and entry 195 pays 170. Its assigned increment is $40-1-96=-57$.
* Requiring that entry 194 also pays 170 before skipping the two charges repairs this particular inversion. This revision was chosen after seeing the failure. It passes both endpoints on every listed setting. The necessity argument still applies since neither of its two comparisons crosses the skipped entries.

The uniform and revised assignments disagree on the contribution of 195 and 196 on the early 27 and 31 pair. **Each assignment separately gives the same pulse dates for the two buyers** while their observed sectors differ. [The comparison at 131](README.md#what-an-account-of-the-clocks-must-explain) therefore tests an implication beyond matching order. An independent phase or energy response on these same records remains open.
