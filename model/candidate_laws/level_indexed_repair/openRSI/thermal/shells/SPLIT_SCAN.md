# Three binary averages test elapsed time at 4300

**2a and 2b · OW-26 and OW-27.** At 4300 the two releases give identical signed inputs on each priority. Yet the [order comparisons at 4720](NEIGHBOUR_CLOCKS.md#a-test-that-can-change-clock-weights-between-releases) predict sharply different readings of a proposed local probe. There is a second route to the difference using directed payments alone. We give the strongest ratio test for two kinds of payment time and show where the prediction can reverse.

[Exact replay](split_scan.py) · [Payment chains](common_rates.json.gz) · [Delivered books](relay_pair.json.gz) · [Finite settings and missed turns](DIGITS.md)

Use bounded Level 202, opening 1477, placement zero, stock one, joint clearance of 8192 at 732 and 2124. On a fresh copy release a single grant at 3892 or 3894. Keep the priorities separate. At **4300** name three events by local credits 371, 373 and 374. Let U be elapsed time from the first to the second and T from the second to the third. Write $X=T/U$. No conversion of clocks across releases is needed.

The [one-unit experiment](FIRST_RESPONSE.md) at 4300 distinguishes the releases. Without changing any payment, [4511's payer at 317](FIRST_RESPONSE.md#without-changing-any-payment) identifies 3892 by 4726 and 3894 by 4300 on this pair. Thus the same trial already contains a record selecting the forecast. The probability comparison below uses the untouched payments.

## Predict a third probability

Use the same probe preparation at 371 on each fresh copy within one release. Ask a fixed binary question at the end of an exposure. Assume that conditional on the controls the yes probability is a reproducible function g of total exposure. Ordinary running adds elapsed time in the observer's own units. Strength s on a segment adds s times its duration. Neither changing strength nor choosing the later stop may change the payments or durations. No other information about the release enters this readout. A fixed quantum preparation, autonomous Hamiltonian scaled as a whole and fixed binary effect suffice. A classical response to total exposure works too.

Draw s continuously and uniformly in $[0,1]$, independently on every trial. No event is timed by an outside observer. Use all shots. Record the three yes frequencies separately.

| Mean | Strength on U | Strength on T | Stop | Yes probability before averaging |
|---|---|---|---:|---|
| A | s | — | 373 | $g(sU)$ |
| B | 1 | s | 374 | $g(U+sT)$ |
| C | s | **same s** | 374 | $g(s(U+T))$ |

The ordinary prefix on the second line matters. Do not read or reset at 373 on that line. By changing variables the three means are averages over $[0,U]$, $[U,U+T]$ and $[0,U+T]$. Thus
$$
 C=(1-\theta)A+\theta B,\qquad
 \theta=\frac{T}{T+U}=\frac{C-A}{B-A},\qquad
 X=\frac{C-A}{B-C}.
$$
The ratios require $A\ne B$. The response g may differ freely **between** releases. A constant detector offset and any common nonzero gain cancel. No frequency, phase, damping model, known spectrum or monotone response is required. The integral is the ensemble prediction of a binary experiment. A discrete list of strengths can have [aliases](DIGITS.md#finite-decisions-including-adaptive-procedures).

**Reserve C.** With a positive affine comparison of 4300 to 4720 within each release, and any nonzero nonnegative combination of contact balls at 4720 chosen separately on each, the observed containments give $X_{3892}>2$ and $X_{3894}<8/13$. Consequently the third mean lies **more than 2/3** of the way from A to B on 3892, **less than 8/21** on 3894. This holds also when B is below A. The fractions differ by more than $2/7$. The [order reader](neighbour_clocks.py) checks both containments and the identical packets. The two inequalities are stronger than the single claim $X_{3892}/X_{3894}>13/4$.

**Errors.** On a simultaneous event with all mean errors at most e, a measured contrast above $2e$ in absolute value establishes nonzero contrast. The computed fraction has error at most $2e/|\widehat B-\widehat A|$ by subtracting the true interpolation from the measured one. For a direct test of $\theta>c$ or $\theta<c$, sign the difference $\widehat C-(1-c)\widehat A-c\widehat B$ by the measured direction of B from A. Require magnitude above $2e$. Independent Bernoulli trials with at least $\log(12/\alpha)/(2e^2)$ shots per mean suffice for the six statistical errors at failure probability $\alpha$ by Hoeffding's bound. Add systematic errors separately. For example a setting distribution within total variation v of uniform can move any mean by at most v. A finite grid requires a separate regularity bound. No uniform lower bound on contrast follows.

## Which clock supplies contrast?

For the [free sharp three-level hypothesis](MISSED_TURNS.md#from-certain-sector-readings-to-integer-constraints) prepare the initial sector and ask for return to **that same sector** on every line. Use period-thirds as units. U and T are congruent to $2b,b$ modulo three for $b=1$ or $2$. The three energy weights are equal. In angular units of $2\pi/3$ per period-third, the two adjacent energy gaps d and f are positive integers. They have the same nonzero residue modulo three since the three phases at a sector advance are distinct cube roots up to a common phase. The return probability is
$$
 g(t)=\tfrac13+\tfrac29\sum_{j\in\{d,f,d+f\}}\cos(2\pi jt/3)
$$
with multiplicities. Integration gives
$$
 C=\tfrac13,\quad A=C+K/U,\quad B=C-K/T,\qquad
 K=\frac{\sin(2\pi d U/3)}{3\pi}
       \left(\frac1d+\frac1f-\frac1{d+f}\right)\ne0 .
$$
Thus this realization guarantees contrast despite arbitrarily many missed turns. A fixed affine readout with nonzero slope preserves that fact. This is a specialization of the integral test, which works without any sharp stops if the measured contrast suffices.

**Installed control.** The [registered dial](../../../RULE.md) and [its exact transition](../../../three_phase.py) give two advances then one on both releases. Pricing one exposure unit per credit predicts $\theta=1/3$ twice under the same scaling hypothesis. More generally a response using only the repeated local records with the same private randomization law gives identical distributions on both trials. The archive supplies the credit advances and orders. It supplies neither the scaled exposure nor the continuous random control. A result favoring the order prediction would challenge the credit-only calibration. It would still require a separate argument to identify the source of a gravitational delay.

## An independent prediction from directed payments

Price each step from receipt to receipt by a positive duration fixed for its directed payment. Include waits. Require additivity along the chain, in any one unit up to a common multiplier per release. Require no radial law. For clarity name the directed payment lists
$$
 a=T_{3892},\quad b=T_{3894},\quad c=U_{3894},\quad d=U_{3892}.
$$
Use the same letters for their sums below. The [reader](split_scan.py) checks the following facts in the original chains.

* Their lengths are 106, 14, 50 and 4. In each list every directed payment occurs once.
* Every payment in b also occurs in a. Every payment in d occurs in c. Even the 46 extra payments of c beyond d all occur among the 92 extra payments of a beyond b.
* The lists therefore give **$a-b>c-d>0$** in common price units. The invariant prediction under separate changes of unit is $R=X_{3892}/X_{3894}=ac/(bd)>1$, or $\theta_{3892}>\theta_{3894}$ at the detector.

The units need agree only when the four sums are compared by subtraction. With maximum price divided by minimum at most H the exact minimum of R is
$$
 \left(1+\frac{92}{14H}\right)\left(1+\frac{46}{4H}\right).
$$
Scale the smallest price to one. Both denominators can have all their payments at H while all extra payments cost one. The reader checks disjointness. Without a bound on H the sharp infimum is one. These are duration hypotheses about payments, distinct from the count of payments in each gap.

## How much can the previous payer matter?

Now price each step by the triple (previous payer, worker handling the receipt, next recipient). Thus a price can change when the same worker pays the same next recipient after a different incoming payment. Use the same positivity, additivity and common scale conventions. Each list still uses every triple at most once. The overlap of a with b falls to eight, that of c with d to three. In particular the turn $4300\to4511\to4300$ occurs in d and in none of the other three lists.

For two lists of lengths m,n with k common triples let
$$
 F(m,n,k;H)=\min_{v\in\{1,H\}}\frac{m-k+kv}{(n-k)H+kv}.
$$
This is the minimum ratio of their prices. The numerator-only terms should cost one, the denominator-only terms H. The remaining ratio is monotone or constant in the common sum, so an endpoint works. The only triples shared across the two minimizations occur in the two numerator-only parts. Hence the sharp minimum of R is
$$
 F(106,14,8;H)\, F(50,4,3;H).
$$
It drops to $13/4$ at the positive root of $158H^2-670H-4606=0$, between 7.9208 and 7.9210. It reaches one at the positive root of
$$
 24H^2-286H-4982=0,\qquad 21.5495<H<21.5496.
$$
Indeed the first common price switches from H to one at $H=98/6$, the second at 47. The minima decrease strictly. Any larger allowed H than the second root permits reversal. At H = 22, assigning the high price to the six b-only turns and all four d turns gives $R=106(47+66)/[(8+132)88]<1$. The same books then support the opposite prediction for which fraction is larger. This last control concerns the triple prices alone. It need not meet the independent radial hypothesis at 4720.

**Opposite signs even with a sharp free clock at 4300.** The equal-price examples alone need not reproduce the sectors. Take 300 units per directed payment and add one on every receipt at 4300. Alternatively price precisely the high turns just specified at 6570, the low ones at 300, then apply the same one-unit correction. The price contrast stays below 22. In both constructions each local gap is one modulo three. A free Fourier probe with period three and one sector step per unit therefore shows the same sharp sectors throughout at 4300. The lists $(a,b,c,d)$ give $(31801,4201,15002,1202)$ and $(31801,41821,33812,26282)$ respectively. The first satisfies both order predictions for X. The second gives $R<1$. The three binary averages separate these alternatives even though the unscaled readings at 4300 agree. No sharp-clock assumption at any other station enters this example.

Run **python3 -IBS split_scan.py**. This is a retrospective test design. The clock and response assumptions must be checked independently of the reserved third probability.
