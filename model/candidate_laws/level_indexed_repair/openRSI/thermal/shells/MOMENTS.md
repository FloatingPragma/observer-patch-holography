# A source measured without the private grant list

**2a and 2b · OW-26 and OW-27.** Fifty observers around a region count **187** units of funding. With two short reports from each interior observer, they can measure a nonnegative distribution of those 187 units on their boundary. They can even identify which two observers exchanged one unit of funding between preparations. The [next experiment](PREDICT.md) uses the distribution to predict a signal on fresh copies without a list of grants.

The unit is one admitted payment. An independent energy comparison is needed to call this mass. The comparison of local reports is a laboratory operation. The service does not automatically send these reports to a common reader.

[Signed boundary books and two door readings](moments.json.gz) · [Acquisition](acquire_moments.py) · [Exact rational replay](moments.py) · [Preparations](PROFILES.md)

## What the observers report

Use the bounded Level 202 opening 1477, placement zero, one reserved unit per worker. Take the [145 interior stations](PROFILES.md#the-preparation) as I and their 50 exterior neighbours as B. Use the quiet start through the first clearance on each station's receipt clock. The 50 report issues and receipts by directed contact. For example, 1338 receives four more payments from the interior than it sends in the northern preparation. The sum over all 50 is $4114-3927=187$. The total equals funding inside because internal payments cancel, stocks return to their initial values and no interior station pays collection. **Six local balances are negative.** Three are −1 and three are −2.

Each interior observer reports just the first door it paid and the first door it pays **after** clearance. To ensure a second reading, on a survey copy grant one extra unit to every interior station after clearance. The difference of the two doors in cyclic order gives the number of earlier issues modulo three. These 145 extra units never enter the earlier balance. A separate [prediction copy](PREDICT.md) receives none of them.

## Remove every unreported complete turn

Let $n_{uv}$ count payments from u to v and $q_u$ be inside funding. Give each boundary observer a test value f and extend it inward by the mean of the three neighbours. Such a function is called harmonic. Since $q_u$ is issues minus receipts, splitting internal and boundary payments gives

$$
\sum_{u\in I} f_u q_u =
\sum_{u\in I,v\in B}(n_{uv}f_v-n_{vu}f_u)
+\sum_{u\in I}\ \sum_{v\text{ in the leftover doors of }u}(f_u-f_v).
$$

To see this, first sum $n_{uv}(f_u-f_v)$ over all issues from inside. On crossings restore the outgoing $f_v$ and subtract the incoming $f_u$. Each complete cycle of three doors contributes zero to the first sum of differences. The leftover doors are precisely the initial zero, one or two doors recovered from the reports. Both terms above are measurable.

One test at a time, put 1 at one boundary station and 0 at the others. This gives **50 weights** $\mu$. They reproduce the left side for every harmonic test by linearity. They are unique, nonnegative and sum to the interior funding. Indeed an interior average of boundary values between zero and one lies in that interval, and the sum of the 50 tests is identically one. This construction uses the reciprocal contacts and the three-door rule. It assumes no propagation in an ambient space.

For exact calculation put $D=3\,\mathrm{Id}-A_{II}$ for the inside contact matrix and $C=A_{BI}$. The positive quadratic form is the sum of squared differences with boundary zero. Every component reaches B, so D is invertible. For weights w on I and B multiplying f on the right above, the observer calculation gives $\mu=w_B+C D^{-1} w_I$. The separate laboratory check gives $\mu=C D^{-1}q$. The replay checks the equations over fractions and compares every weight. On the northern preparation they range from 0.6530 to 10.6897, rounded. Changing any of the [60 triples](PROFILES.md) preserves every weight by the averaging identity.

## Which unit moved?

Write $(a,b)$ for the integer coordinates of a contact at $(a/2,\sqrt3 b/2)$ in the [local chart](RADIAL.md). The replay checks the mean condition for each of the following five tests on every interior station.

| Preparation | 1 | a | b | $a^2-3b^2$ | $ab$ |
|---|---:|---:|---:|---:|---:|
| Northern or southern | 187 | −466 | −42 | −2360 | −336 |
| One move inside | 187 | −480 | −36 | −2280 | −288 |
| One moved outside | 186 | −474 | −36 | −2316 | −288 |

On the promise of a single internal move the difference identifies **1739 to 1574**, the only match among 20,880 ordered pairs. In fact the first two coordinate differences give the nonzero complex displacement d. The last two give the difference of complex squares for $a+i\sqrt3 b$. Dividing that by d recovers the sum of the endpoints. Sum and difference recover both, without a direction fit.

Moving a unit instead to 1229 outside I changes the balance to $4174-3988=186$. Only 1322, 1338 and 1860 change their net readings, from 5, 4 and 5 to 6, 3 and 4. The two priorities and both traversals give the same results. The five moments suffice for a single move. The stronger chain prediction uses all 50 exact weights.

Run **python3 -IBS moments.py** here. Use **python -B acquire_moments.py** in the simulator environment for the native comparison.
