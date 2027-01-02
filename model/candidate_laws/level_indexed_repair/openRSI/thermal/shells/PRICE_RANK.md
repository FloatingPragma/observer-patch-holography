# How many fixed tick prices can give the square-root ratios?

**2b · Bounded Level 202 opening 1486.** On the original 1,041 splits, the proposed exact duration ratios require a **sum of local price dimensions of at least 274**. Add the dimension over the rationals of the price list at 19 to that of the list at 40. A [six-bit memory at each station](#can-a-timer-remember-its-way-out) still falls short for the exact ratios. A shared price counts once in each local dimension. At least one station needs dimension 137 or more.

**Thirteen recorded blocks exclude every fixed price per pair of door phase and mark advance**, even with a fixed extra duration at each station per block. With nonnegative prices [nine recorded blocks](#a-measurable-error-on-nine-recorded-blocks) force an error above **0.25%**. This exclusion concerns only full-block durations. It needs neither synchronization of the clocks nor a stationary conversion for the individual payments inside a block.

[Exact replay](price_rank.py) · [Two-cut readings](TWO_CUTS.md) · [Complete turns](CYCLES.md) · [Different test using the order of payments](POOLED.md)

## Which readings enter

Use command, shift and route zero, thresholds 113 and 118. After first clearance give X to 3 and $1040-X$ to 10. Repeat this purchase 104 times, clearing each time without resetting. Test each priority separately. On such a complete block the [door balances](CYCLES.md#why-104-works) give the receipt counts L at 19 and R at 40,

```math
L=12(832+X),\qquad R=12(1872-X).
```

The [two-reader archive](two_cuts.json.gz) records **five purchases** at each split. The first two let 8 and 23 recover X from their final link counts and the parity of their summed first counts. The complete-block counts on the full menu follow by the theorem. Separately the replay reads all 104 purchases at 23 distinct splits from [complete turns](cycles.json.gz), [tangent trials](tangent.json.gz) and [the original line in the funding comparison](modular_source.json.gz), matching the first five purchases by digest. The 13-split and nine-split tests below use only that complete-block evidence.

Let $A_X,B_X$ be the positive durations assigned to the matched block at 19 and 40 respectively. Test the hypothesis

```math
\frac{A_X}{B_X}=g\sqrt{L/R}
```

with one fixed positive gain ratio g. Both durations may vary by a common factor from one preparation to the next. Assume each is an exact rational linear combination of fixed prices at its station. The rational coefficients can vary arbitrarily with X and the entire available history. This covers sums of prices, averages over finitely many repetitions and any selection of terms by local information. Including a fixed extra wait amounts to including one extra price if needed.

For example, a deterministic clock with finite memory reading a periodic sequence of local postings and mark **increments** eventually repeats its memory and position in that sequence. With a fixed price per transition its mean duration per input period is a rational combination of its prices. The [repetition argument](SIX_CUTS.md#recovering-the-ratio-when-the-boundaries-are-unknown) illustrates how increments repeat even when the absolute marks keep growing. Applying the square-root comparison to those mean durations would impose the same bound. Observing a repeating pattern alone does not require such a calibration.

## The rank test

Write $c_X=L/R$. Choose any one baseline $c_0$ in the panel, where subscript 0 here denotes the chosen row. For every $c_X/c_0$ form the vector of prime exponents modulo two. Its nonzero entries are just the primes occurring an odd number of times in $L R L_0 R_0$. Let d be the rank of these binary vectors. Equivalently, select d ratios such that no product of a nonempty subset is a rational square.

**Claim.** If the two local price dimensions are a and b, then $a+b\ge d+2$.

Select those d rows and the baseline. Put $r_i=\sqrt{c_i/c_0}$, so $r_0=1$. Write p and q for bases of the two lists, absorbing the common factor $g\sqrt{c_0}$ into q. For rational row vectors $U_i,V_i$ the requirement reads

```math
U_i p-r_i V_i q=0,\qquad i=0,\ldots,d.
```

Both terms are nonzero on every row. Over the field K generated over the rationals by $r_1,\ldots,r_d$, each of those d roots admits a sign change fixing all the others. To see this, adjoin the roots successively. If a new root already lay in the previous field, each earlier sign change would send it to itself or its negative because its square is rational. In the basis of products of distinct earlier roots, no two products have the same signs under all these changes. The new root would have to be a rational multiple of just one product, contradicting the binary independence. Thus each step doubles the degree, extends the product basis and allows both signs, proving the assertion by induction.

Now suppose the $d+1$ rows $(U_i,-r_iV_i)$ have a linear dependence over K. Change the sign of just $r_j$ for any $j\gt 0$, including the effect of this field operation on the coefficients of the dependence. Evaluate the resulting row identity on the **original real** vector $(p,q)$. Every row except j still gives zero. Row j now gives $2U_j p\ne0$. Its coefficient must vanish, and therefore so did the original coefficient. This leaves only the nonzero baseline row. Hence there is no dependence. A nonzero minor over K stays nonzero over the reals. The $d+1$ independent equations also have a nonzero solution, so they need at least $d+2$ columns.

| Domain | Relative rank d | Minimum sum of dimensions forced by this test |
|---|---:|---:|
| Thirteen recorded blocks below | 12 | 14 |
| All 23 original splits in the three complete archives above | 14 | 16 |
| All 1,041 original splits using the complete-turn theorem | 272 | 274 |

The replay uses integer factorization and binary elimination, checking two choices of baseline. The bound counts local rational dimensions. It is not a bound on the number of parameters needed to specify a rule. A single formula can generate arbitrarily many rationally independent durations.

## Thirteen blocks test a joint price table

Take these X values, selected after inspecting the archives,

~~~text
2  3  4  13  115  116  312  313  317  380  381  520  521
~~~

One can check the rank of this panel by hand. At balance, X = 520, the ratio is one. The following pairs give a split and a prime appearing with odd exponent in $(832+X)(1872-X)$ only there among the remaining splits. Remove each indicated split before checking the next. This proves independence of the twelve relative classes.

~~~text
(2,139)   (3,167)   (4,467)    (115,947)  (116,439)  (313,1559)
(317,383) (380,373) (381,1213) (521,193)  (312,3)    (13,5)
~~~

At each station price consecutive receipt gaps by the pair $(j\bmod 3,\Delta)$, where j is the ending receipt ordinal from the opening cut and $\Delta$ is the increase in the raw opposite mark. The ordinal class identifies the phase of the intervening issue because receipts and issues alternate with a repeating three-door order. Allow a separate arbitrary real price for every pair at each station. Use the same rule across the intermediate purchase cuts. Add any fixed block correction per station to account for the intervals before the first and after the last receipt.

With $3m$ receipts the three gap counts by ending phase 0, 1, 2 are $m,m-1,m$. Give each phase its zero-advance price first. This contributes a linear combination of m and 1, including the block correction. For the other gaps add the corresponding price differences.

* At 19 the nonzero advances are 3 and 6, apart from **one advance of 2 in phase 2** in every block. The exception goes into the constant. There are at most six other counts, two for each phase. Thus every block duration lies in the rational span of at most **eight** fixed numbers.
* At 40 every nonzero advance is 3. There are at most three other counts, giving a span of at most **five** fixed numbers.

The [reader](price_rank.py) checks the phase pattern and these histograms at both priorities. Thus the durations have total dimension at most $8+5=13$, while the exact ratios require at least 14. This test permits arbitrary interactions between phase and advance. A dependence on earlier events or varying boundary waits would require a new dimension count.

## What could distinguish the readings?

Already at X = 520 and 521, a clock made of one fixed tick per station with arbitrary rational multiplicities has a rational ratio of ratios. The square-root prediction is $\sqrt{1353/1351}$, irrational. With a specified pair of counters and known multiplicities this gives a numerical test. Without bounds on the multiplicities, rational approximations can be arbitrarily close. **No positive experimental error margin follows from rational rank alone.** Compare the [finite contrast bound using four other preparations](POOLED.md).

For a control on the algebra, the linear ratio $gL/R$ needs only one price at each station. Also, pricing the whole block directly by its square root evades a small fixed price list. Neither observation shows that a clock respects the order or duration of individual transfers. The comparison of proper durations remains a physical premise.

## A measurable error on nine recorded blocks

Now impose **nonnegative** fixed prices, including the optional fixed term, and use the actual counts. On these nine full blocks at least one prediction must satisfy

```math
\left|\frac{A_X}{g r_X B_X}-1\right|>\frac{1}{400}, \qquad r_X=\sqrt{(832+X)/(1872-X)} .
```

This allows any positive gain g and separate price tables at the two stations. It requires no dates within the blocks. To test it with uncertain durations use simultaneous bounds on the ratios. A gain and prices that still fit those bounds must satisfy the same exclusion.

| X | 3 | 4 | 116 | 317 | 662 | 663 | 723 | 728 | 1027 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Weight w | 7382 | 3944 | −6557 | −15000 | 6189 | 56 | 9098 | −52 | −5059 |

For each observed phase and advance pair let $N_X$ count its occurrences at 19 and $M_X$ count them at 40, considering each station's own columns separately. Include a column of ones for the fixed duration at each station. Count every gap from receipt 1 through the last, using the ending ordinal modulo three and the change in the delivered count. The [reader](price_rank.py) verifies, separately at both priorities,

```math
\sum_X w_X N_X>0,\qquad \sum_X (400w_X+|w_X|) r_X M_X<0
```

on every respective column. For the second sign it rounds $10^{10}r_X$ up for positive coefficients and down for negative ones, using integer square roots. The weights were selected on these records. The inequalities are exact checks of the entire class of prices.

Multiplying by the prices gives $\sum w_X A_X\gt 0$ since some used prices must be positive. Yet if all relative errors were at most $1/400$, then

```math
\sum_X w_X A_X\le \frac{g}{400}\sum_X(400w_X+|w_X|)r_X B_X<0.
```

This contradiction uses nonnegativity and the recorded multiplicities. A signed timing correction, a price depending on earlier history or a varying boundary cost requires a separate test.

## Can a timer remember its way out?

A price may depend on **the last k binary answers** as well as phase. Each answer records whether the delivered mark increased. Allow any fixed table, one per station, pricing a gap just before the ending receipt from the k preceding bits, or just after it using a window including the new bit. Use a fixed initial phase and history with a fixed padding convention using bits. Carry the window across purchases and allow a fixed extra duration on the whole block. A single convention must apply across all grants at a given station. The total number of priced gaps has fixed residue modulo three because both complete counts are multiples of three.

On the 1,041 splits even **six bits at each station** cannot give the exact square-root ratios. This test is independent of the actual bit words and the signs of the prices. A fit on a smaller menu can still work.

To see why, view the count of each price as the count on an edge of a directed graph. A vertex is a phase and the last $k-1$ bits. Each new bit appends to the word, drops its first bit and advances the phase. Thus the two edges out of each vertex index exactly the two corresponding k-bit prices. For a price based on preceding bits, the new bit on the edge is the last bit **already known** when the price is set. The initial vertex is fixed. There are $V=3\cdot2^{k-1}$ vertices and $2V$ edges. The graph is connected since a sufficiently long string can set the final word with any desired phase.

The signed incidence matrix has rational rank $V-1$. A left null vector must be constant across every edge. It sends an edge count vector to the final vertex indicator minus the initial one. The possible final vertices number at most $2^{k-1}$ by the fixed final phase. Thus the rational span of the count vectors has dimension at most

```math
(2V-(V-1))+2^{k-1}=2^{k+1}+1 .
```

This bound **already allows a constant term**. Append one count of a fixed charge to every row. Differences from any one such row have last coordinate zero and their incidence images span at most $2^{k-1}-1$ directions. Add the baseline row back to obtain the displayed bound. Taking the scalar product with any real price list cannot increase rational dimension. Apply the rank test to bases of the resulting duration spans. With six bits the sum is at most $129+129=258$, below 274.

An **absolute** law $A_X=a\sqrt{L_X}$ with fixed a, or its counterpart at 40, is even more demanding. Each endpoint count divided by 12 ranges from 832 to 1872 inclusive. These integers have **914 distinct square classes**. Square roots in distinct classes are rationally independent, by the product basis for independent roots used above. Eight bits give at most 513 dimensions at a station. This stronger obstruction uses a fixed absolute scale across settings.

These counts leave timers with additional states, special initialization, variable cut charges or more memory open. They supply no numerical error tolerance for such timers. The nine-block margin uses a separate argument on a smaller class.

## If the funding domain grows

In the integer balance model with adequate capacity, the [general complete-block equations](SIX_CUTS.md) give $L/R=(27G_3+12G_{10})/(12G_3+27G_{10})$ when only 3 and 10 are funded. Choose an odd prime p and the power of two h with $h\lt p\lt 2h$. Give $G_3=9p-4h$ and $G_{10}=9h-4p$, both positive. Then $L/R=p/h$. Each new prime contributes its own odd coordinate, independent of all the others. Together with a balanced baseline these ratios require arbitrarily large local dimension sums. This is an extension of the complete-turn calculation with unbounded grant and record capacity. It makes no assertion of such capacity on the bounded opening.
