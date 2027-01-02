# One bit changes which clock fits

**2a and 2b · Level 0, seed 1744.** Can the two observers on the [four switches](README.md) reproduce the square-root clock ratio using a fixed price for each signed contact? They cannot, even if each ratio may miss by 134 parts per billion. Letting 11 remember whether the previous entry was an issue suffices for the four complete-block ratios. The resulting prices fail a separate order test on individual payments. A fifth donor placement separates that particular fit from the square-root rule. The readings establish what these clocks would predict on the level-indexed repair reference law. Their prices are supplied and the final law remains open.

[Matched cuts and assumptions](CROSSING.md) · [Original books](books.json.gz) · [Additional books](crossings.json.gz) · [Exact check](one_bit.py) · [Native acquisition](crossing_acquire.py)

## What a price per contact can cover

At either intake priority use the 11 → 18 payments numbered 25, $25+p$ and $25+2p$. As in the original comparison, each station includes the first marker of each block and excludes the last. For the four placements in order write $p=a/3$, $q=b/3$, where $a$ counts credits at 11 and $b$ counts issues at 18. We test whether the ratio of the two local durations is proportional to $\sqrt{p/q}$ with a single unknown positive gain.

At 11 the three issue counts are each $p$, and the three receipt counts are 240, 240 and $q$. At 18 these counts are $q$ per door and 240, $n$ and $p$, where $n$ counts payments from 31. Both copies satisfy $8p=1680+n$ and $8q=1200+3n$. All twelve quantities are affine in $n$. Any durations $U(n),V(n)$ obtained by adding fixed prices for the respective signed contacts are therefore affine. If the two totals are positive and their ratio agrees exactly on all four rows, then

$$
U(n)^2 (1200+3n)=K V(n)^2 (1680+n)
$$

for some positive $K$. The difference has degree at most three and four distinct roots, hence vanishes identically. At $n=-400$ the left polynomial has a root of odd multiplicity and the right has even multiplicity or no root. This is impossible.

For a quantitative comparison use the cross ratio

$$
J(a,b,c,d) = \frac{(a-b)(c-d)}{(a-c)(b-d)}.
$$

Every nonconstant quotient of two affine functions of $n$ has $J=5/9$ at $n=176,192,200,240$, by cancellation in the four differences. The target values divided by their common gain are

$$
\sqrt{29/27},\quad\sqrt{39/37},\quad\sqrt{47/45},\quad 1.
$$

Even allowing a relative error of 134 parts per billion in each of these four **ratios**, every choice is strictly decreasing and has $J>5/9$. On this order $J$ increases in its first and third arguments and decreases in its second and fourth. The smallest value therefore uses the lower endpoints for the first and third and the upper endpoints for the second and fourth. The reader brackets each square root to $10^{-12}$ and proves the strict inequality by multiplication. This is a small exclusion margin on four placements. No timer resolution of this kind has been established.

## A competing clock with one bit

At 18 charge one half per entry plus one extra for a credit from 11. This gives $p+3q$. At 11 remember only whether the previous entry was an issue. On an issue at door 1 following an issue add a premium $C$. For door 2 in the same situation add $D$. The preceding door must have been 0 or 1 respectively since the doors cycle. The initial bit comes from the preceding entry on the same book. Let $N_{01},N_{12}$ count the premiums. At either priority both copies give the following table.

| Ninth donor | p | q | N₀₁ | N₁₂ |
|---:|---:|---:|---:|---:|
| 15 | 232 | 216 | 176 | 142 |
| 35 | 234 | 222 | 180 | 138 |
| 28 | 235 | 225 | 180 | 145 |
| 31 | 240 | 240 | 240 | 0 |

The four numerical columns after the donor form a matrix with determinant −172800. Define $A,B,C,D$ by solving that matrix against the vector of $(p+3q)\sqrt{p/q}$. The reader checks by Cramer's rule and rational enclosures that

$$
3<A<3.001,\quad 0.998<B<0.999,\quad
0.001<C<0.002,\quad 0.0004<D<0.0006.
$$

At 11 charge one half per entry, an additional $A/3-1$ per issue, $B$ per credit from 18, and the two premiums. The total is $Ap+Bq+CN_{01}+DN_{12}$. Each entry has a positive price. Both priorities reproduce all four target ratios with the same prices and one local bit at 11. This is an interpolation of the four complete-block totals. The same arithmetic permits a separate check on individual event dates.

## The same prices fail on three individual payments

At x = 31 let A count payments from 11 to 18 and B those from 18 to 11. On each book locate A25, B26 and A26. Number local postings from one at release. Call the duration of the first gap $L$ and of the second $R$. As above, assign each payment the date **just before** its posting on that book.

| Intake order | Postings at 11 | Postings at 18 | $L_{18},R_{18}$ |
|---|---|---|---|
| Ascending | 150, 153, 156 | 149, 153, 155 | 3, 1 |
| Descending | 150, 151, 156 | 151, 153, 157 | 2, 2 |

At 11 the A25 issue follows another issue. Its price is $A/3-1/2+C$ using the coefficients above. In ascending order the first gap adds two half-price credits. In descending order the first gap contains only that issue. Thus $L_{11}<2$ for either priority. The two gaps together cost exactly four at 11 by the last fitted row, since its 240 copies are identical including the initial bit. Hence $L_{11}<R_{11}$.

In any common comparison with issue no later than receipt, the first interval at 11 contains the first at 18. The second at 18 contains the second at 11. After conversion to common units this requires

$$
L_{11}\ge L_{18}\ge R_{18}\ge R_{11}.
$$

No fixed positive gain at either station can reverse the ordering of its two computed durations. Thus using these fitted prices to date every posting contradicts the order of the same payments. The interpolation of complete copies still holds. The contradiction concerns this price list and endpoint convention. Other distributions of time inside the complete copies remain open.

## A fifth switch separates the predictions

Keep the fitted prices and put the ninth grant at 36. The same eight fixed donors, 2,199 units per donor, opening and service give two repeating copies on cuts 25, 147, 269. The new row $(p,q,N_{01},N_{12})$ is $(122,120,92,75)$. The native check uses both priorities and both traversal directions. This placement was explored in the arithmetic search for repeats before the clock comparison.

* At 11 there are 366 credits per copy and at 18 there are 360 issues. Duration proportional to count predicts a ratio of 61/60 relative to the ratio at 31.
* With squared duration proportional to count, this relative ratio becomes $\sqrt{61/60}$, greater than 1.008298.
* The fitted one-bit clock gives a relative ratio strictly between 1.008283 and 1.008285.

A separate control uses the original replay at 31, suppressing alternate services there. Its row is $(225,195,165,135)$. The same price list predicts between 1.074106 and 1.074108, below $\sqrt{225/195}$. This control is outside the registered alternating service. These two comparisons separate this particular fit from square-root pricing. Other one-bit clocks remain possible. Neither comparison measures elapsed time.

* Run `python3 -IBS one_bit.py` for the exact bounds and the comparison at 36.
* Run `python3 -IB crossing_acquire.py` with the model dependencies to reacquire the extra records. For 36 these include all 38 worker books through the same 1,466 lane visits as the original four placements. The visit count checks service and supplies no elapsed time.
