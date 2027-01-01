# Can one extra entry change a flight prediction?

**2b · [The 64 dispatch settings](../../../../radar/DISPATCH.md) at bounded Level 202, q97, seed 1477.** On 55 of them the comparison turns on just one additional signed entry at 106. Give that entry at most one unit of local pulse time at 170 and flight 14 from 170 to 131 **must exceed** flight 12. The other nine settings need tighter limits or a comparison of rates across preparations.

Use only the 64 settings here. Keep the four outside readers 77, 106, 50 and 71 and the pulses after 18's receipt 57. At each pulse let $X$ give the four lengths of the signed prefixes in its causal past. These lengths are reconstructed from the shared records. The laboratory knows the purchase. A received mark available immediately to an observer is a different reading.

Allow dates on **each purchase** of the form

$$
 t(A_i)=a+(i-1)p+f(X_{A_i}),\qquad
 t(B_j)=b+j+f(X_{B_j}).
$$

Here $A_i$ is the $i$th receipt at 131 from 170, $B_j$ the $j$th receipt at 170 from 135. Dates are in units of the local B increment $Q$, so $p=P/Q>0$. A complete gap between B pulses can include the change in $f$. The common function of the four lengths and both origins may change with the purchase. All signed entries increase strictly on each book. Each issue precedes its matching receipt. There is no assumed service period or upper bound on handling.

Test the additional hypothesis that one extra signed entry increases $f$ by at most $c\ge0$. Equivalently for coordinatewise $U\le V$ require

$$
 f(V)-f(U)\le c\sum_{k=1}^4(V_k-U_k).
$$

The proof needs this only on the indicated comparable pairs. The examples attaining the limits use the same nonnegative price on all four readers. No causal order can upper bound such a price by itself. Increasing the coefficient of any of these prefix lengths preserves every ordered pulse comparison because the prefixes are nested along causal paths.

[A separate test at 71](ISSUE.md) bounds the contribution of an issue to a particular receiver.

## The sharp limits on a single purchase

Let $S_i$ be 170's issue of payment $i$ to 131 and $F_i=t(A_i)-t(S_i)$ its flight. The table gives a function $g(c)$ for each setting. Up to and including the last column, the sharp infimum of $F_{14}-F_{12}$ is $2g(c)$. The actual difference is strictly larger. Above that threshold both signs are feasible. Use a fresh $p$ per purchase.

| Setting | Count | Earlier comparison | $g(c)$ | Largest $c$ forcing a positive difference |
|---|---:|---|---|---:|
| All other dispatch targets | 55 | $A_5\prec B_7$ | $(1-c)/7$ | $1$ |
| Reverse priority at 131 | 3 | $A_5\prec B_7$ | $(1-19c)/7$ | $1/19$ |
| Reverse at 170 on A or C | 2 | $A_2\prec B_4$ | $(1-24c)/10$ | $1/24$ |
| Reverse at 170 on B | 1 | $A_2\prec B_4$ | $(1-18c)/10$ | $1/18$ |
| Move 27–71 on B, including priority controls at 77 and 106 | 3 | $A_3\prec B_5,\ A_2\prec B_4$ | $\max((1-24c)/9,(1-20c)/10)$ | $1/20$ |

For an earlier comparison $A_i\prec B_{i+2}$ write $n$ for the total increase of the four lengths. It is the coefficient of $c$ in the corresponding numerator. On the 55, $X_{B_7}-X_{A_5}=(0,1,0,0)$. The [records](../../../../radar/compared.json.gz) also give, on all 64,

$$
 B_{15}\prec S_{12}\prec S_{14}\prec B_{17},\quad
 X_{A_{12}}=X_{B_{15}},\qquad X_{A_{14}}=X_{B_{17}} .
$$

Since $B_{15}\prec A_{12}$, subtraction gives $(12-i)(p-1)>1-nc$. The dispatch interval is strictly inside the B interval. Thus

$$
 F_{14}-F_{12}>2(p-1)>2g(c).
$$

In particular on the 55, one need only check the increase between the two specified prefixes at $A_5,B_7$. At the earlier fitted price $12/40$ for the 106 entry, the bound is $1/5$. That price was selected on records and remains a calibration premise.

## How well must rates transfer?

Let $e\ge0$ bound the largest minus the smallest $p$ on the 64 settings. On any chosen one the exact criterion for the sign to be forced is

$$
 \max\{g(c),(1-c)/7-e\}\ge0 .
$$

Where this holds the sharp infimum of the flight difference is twice that maximum. Consequently **all 64** signs are forced exactly for

$$
 c\le\max\{1/24,\ 1-7e\}.
$$

The extra inequality follows from any one of the 55 witnesses. For instance when $c=1/2$, an allowed rate spread $e=1/14$ still forces every sign. A slightly larger spread permits a reversal. Rates and per-entry values are independent inputs to this test. The other purchases in the [larger study](../../../../radar/DISPATCH.md) can further constrain rates if included.

## Why the bounds can be approached

Use $f(X)=c\sum X_k$ and $b=0$. The [exact replay](price.py) uses the latest B pulse preceding each A and the first B pulse after it in causal order. Choose $a$ halfway between its greatest lower and least upper limit. Check every comparison, including both local chains. These tests also suffice to extend dates to the remaining entries by [insertion in the gaps](README.md#how-to-check-the-dates).

First put $S_{12}$ at $B_{15}$ and $S_{14}$ at $B_{17}$ as limiting dates. To get strict assignments, move the first issue a small amount later and the second a small amount earlier. Indeed $A_{11}$ precedes or has been heard by $B_{15}$, $A_{13}\prec B_{17}$, and both flights have positive duration on every strict pulse assignment used below. The indicated B pulses are adjacent to the issues within the B list on the required sides. Earlier or later marked ancestors and descendants on either chain impose no additional constraint. With these limiting issue dates the difference is exactly $2(p-1)$.

* Let $T$ be the last column in the table. At $c=0,T$ and at the corner $1/60$ of the last row the replay checks weak order for $p=1+g(c)$, and strict order after adding $1/1000$ to $p$. Interpolate between successive corners and mix in an arbitrarily small fraction of the strict solution. All date inequalities are linear in these variables.
* At $c=T+1/20$ the choice $p=999/1000$ gives strict order with both limiting flights positive. Mixing this with the weak solution at $T$ allows a negative difference at every larger allowance. The issue shifts can be taken arbitrarily small. Positive differences remain possible using the earlier solutions.
* The replay also verifies the **same** constructions for all 64 using the first row's $g$ and $T$, including the strict and reversal controls. For $0\le c\le1$ all other settings can therefore approach the common rate $1+(1-c)/7$ from above. On the chosen setting interpolate between its own lower rate and the common one. If $c>T$, use the negative example just constructed as the lower rate. It can have a smaller coefficient than the allowance, which is permitted. This supplies every intermediate rate in the limit. For positive allowed spread choose rates just inside its bound, and for zero spread use the common construction throughout. If both sign tests fail there is room for a rate strictly below one. For $c>1$ even the common reversal works.

Run `python3 -IBS price.py` in this directory. The reader pins the existing projection and checks distinct settings by funding, opening and priority. The result is a conditional test of travel separately from waiting. It does not determine the physical price of an outside entry, the source of a delay or a gravitational field.
