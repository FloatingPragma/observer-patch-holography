# Does order really help?

**Yes, even against an optimal reader of the sums.** Use the [two location experiments](FIELD.md) of Janus Crossing. In each bank choose one of the 80 sending homes uniformly. Use fresh independent ideal draws. Supply the bank and all homes' second signed directions in the first channel for the ten words after launch. Compare these with the sum of each word in the same frame. Give no other readings.

| Preparation | Ordered accuracy at least | Accuracy from sums alone | Information from sums below |
| --- | ---: | ---: | ---: |
| Central marks | 77.91% | 70% upper bound | 2.298 nats |
| Change at 3 | 84.78% | 70% upper bound | 2.440 nats |

These are finite probability bounds. The [seeded results](field.json) are separate. The theoretical ordered reader breaks a likelihood tie by choosing any maximizer. In scoring the runs we count only unique correct answers. Janus is the reference candidate. This result belongs to Crossing. The final law remains open.

[Integer bounds](capacity.py) · [Checks](test_field.py) · [Detector and likelihood](FIELD.md#a-signal-that-disappears-on-a-single-word)

## 2a · Ordered directions

Let $p_i$ be the distribution of the complete ordered reading when home $i$ sends. At each reading the sum of the 80 weights less their maximum is bounded above by the sum of all unordered pair minima. Integrate and divide by 80. The error of a maximum likelihood decision is at most

$$
 \frac1{80}\sum_{i<j}\sum_z\min(p_i(z),p_j(z)).
$$

For each pair we can upper bound the overlap by twice the error of **any** equal-prior decision between them. Use only the $d$ places where the two predicted change signs differ. The [likelihood factorization](FIELD.md#a-signal-that-disappears-on-a-single-word) makes these comparisons independent, including overlapping words. For $k$ oblique dot products among the three, let $s=+1$ when the observed sign favours the true choice. Its joint probability with $k$ is

$$
 \binom3k\frac{5^k+s\sqrt{5^k}}{432}.
$$

With $k=0$ the sign decides without error. Otherwise give the favoured choice 12, 5 or 2 votes for $k=1,2,3$ respectively. Split ties evenly. Thus after $d$ steps twice the pair error is twice the negative tail plus the tie mass of a walk with these signed jumps. Discard paths that encountered a decisive sign.

The [calculation](capacity.py) rounds each jump probability up to a multiple of $10^{-9}$ by integer square root and each convolution cell upwards at the same precision. Positive entries preserve upper bounds. The six rounded jump probabilities sum to less than one. The integer accumulators are bounded by $10^{18}$ before rescaling, with the largest input cell checked at every step. The [checks](test_field.py) compare a separate direct convolution through 280 steps, covering every pair. The resulting accuracy floors are $1558210839/2000000000$ and $67828649561/80000000000$.

## 2a · Word sums

Write $J$ for the unknown sender. Work at one receiving home first. Use uniform triples as the reference. For each sum $b$, let $q_b$ be its reference probability. With the two end vectors $u,v$ from [the sum calculation](FIELD.md#what-summing-loses), define conditional averages

$$
 g_b=E[u\mid b]=E[v\mid b],\quad
 H_b=E[vu^\top\mid b],\quad C_b=H_b-g_b g_b^\top.
$$

Reversal exchanges the ends. Negating the triple sends $g$ to $-g$ and leaves $H,C$ unchanged. Each triple separately has the reference distribution even conditional on $J$. The [enumeration](capacity.py) takes the 1,728 triples in the installed port frame, keeping the rational and $1/\sqrt5$ terms separately. It gives

$$
 a=E_q\|g\|^2=49/297,\qquad b_4=E_q\|g\|^4=13451/299475.
$$

An average symmetric matrix invariant under the icosahedral turns is scalar. Commuting with the fifth-turn about each vertex makes all six axes eigenvectors. They are pairwise nonorthogonal and span the space. In particular $E_q[gg^\top]=aI/3$ and $E_q[\|g\|^2gg^\top]=b_4 I/3$.

### How much can the previous words predict?

After word $t$ let $r$ be the conditional mean of its right end given the local sums so far **and** $J$. Write $\sigma$ for the predicted change to the next word. The next sum has probability $q_b(1+\sigma r\cdot g_b)$. After it the mean is

$$
 r'=g_b+\frac{\sigma C_b r}{1+\sigma r\cdot g_b}.
$$

This follows by weighting the next triple by $1+\sigma r\cdot u$. Ignore zero-probability observations. Pair each sum with its negative when computing the second moment. The odd terms cancel and

$$
 E[\|r'\|^2\mid r,\sigma]
 =a+E_q\frac{\|C_b r\|^2}{1-(r\cdot g_b)^2}.
$$

When $\|g_b\|=1$ the end vectors are constant and the fraction contributes zero. Otherwise use $\|r\|\le1$ and bound the denominator below by $1-\|g_b\|^2$. The average of $C_b^\top C_b/(1-\|g_b\|^2)$ is scalar. Its trace is at most $1/3-a$. Indeed, conditional Cauchy–Schwarz bounds the squared Frobenius norm by the product of the two conditional end variances. Those two variances are equal and each is at most $1-\|g_b\|^2$. Their common average is $E\|v\|^2-a=1/3-a$ by the second moment of a uniform port.

We obtain a deterministic sequence bounding $E\|r\|^2$,

$$
 R_1=a,\qquad R_{t+1}=a+(1/3-a)R_t/3.
$$

### Subtract the common prediction

For $\|w\|\le1$ let $D(w)$ be the relative entropy in natural units of $q_b(1+w\cdot g_b)$ against $q_b$. Pair opposite sums again. With $x=w\cdot g_b$ the even part of $(1+x)\log(1+x)$ lies between $x^2/2$ and $x^2/2+x^4/5$. Its series has coefficients $1/[2n(2n-1)]$ on $x^{2n}$. The terms after the first have coefficient sum $\log 2-1/2<1/5$. Continuity gives the endpoints. Hence

$$
 \frac a6\|w\|^2\le D(w)\le
 \left(\frac a6+\frac{b_4}{15}\right)\|w\|^2,
$$

using $x^4\le\|g_b\|^2 x^2$.

Let $\bar w$ be the mean of $w=\sigma r$ given the preceding local sums alone. The conditional information about $J$ in the next sum is the expectation of $D(w)-D(\bar w)$, by expanding the two likelihoods against the common reference. Let $\mu_{ht}$ be the mean predicted change sign over the 80 senders for this home and transition. For the most recent sum $B_t$,

$$
 E[\bar w\mid B_t]=\mu_{ht}g_{B_t},\qquad
 E\|\bar w\|^2\ge a\mu_{ht}^2.
$$

Indeed $B_t$ alone is independent of the sender and $E[r\mid B_t,J]=g_{B_t}$. This subtraction prevents a change common to many candidate senders from being counted wholly as information about the sender.

## 2b · All receivers together

Given $J$, homes have independent command streams on these preparations. Unconditionally, their joint entropy is at most the sum of the separate entropies. Thus the joint information is at most the sum of the local bounds. The first sum at each home gives zero information. For the remaining nine transitions,

$$
 I\le \sum_{h,t}\left[
 \left(\frac a6+\frac{b_4}{15}\right)R_t
 -\frac{a^2}{6}\mu_{ht}^2
 \right].
$$

The [exact fractions](field.json) are below 2.45 nats in both banks. If a reader succeeds with probability $p$, its success probability under an independent uniform sender and the same marginal data is $1/80$ if it always guesses. Fill any abstentions arbitrarily. Grouping the joint distribution and the product distribution by success and failure can only lower relative entropy by the log-sum inequality. Therefore

$$
 p\log(80p)+(1-p)\log(80(1-p)/79)\le I.
$$

The left side increases for $p>1/80$ and exceeds 2.45 at $p=0.70$. The [rational check](test_field.py) uses $56^{14}(24/79)^6>2.72^{49}$ and $e<2.72$. This excludes 70% even if the reader uses the joint distribution of every sum across every receiver.

These bounds compare single releases at fixed resolution and preparation class. Additional channels, more releases with the same unknown sender or an exposed preparation label change the experiment.

## 2b · How many early observations can suffice?

The [separate groups](FIELD.md#do-two-groups-agree-and-predict-a-third) have the better, ordered instrument. Even so, a single group has too little information for reliable location. **In either bank every one of the eight early group choices has accuracy below 65%** under the corresponding uniform twenty-address prior. For senders in 0 through 19 with receivers in 60 through 79, and with these roles reversed, the bound is below 28%.

There is also a design limit independent of that division of addresses. With the same channel and prior, even arbitrary binary templates need **at least 121 comparisons** for 90% accuracy. This is a necessary count for an example design target. It gives no guarantee that 121 suffice. Twenty homes reading seven words each give only 120 adjacent comparisons. The limit concerns the chosen signed direction alone. Giving the detector both signs, another channel or a new type of measurement changes it.

To prove this, each edge triple exposes one noisy input sign with reliability $5^{-k/2}$ when $k$ of its three factors are oblique. The probabilities of $k=0,1,2,3$ are $(1,15,75,125)/216$ regardless of input. The ordered likelihood already factors through these observations, and they are independent conditional on the launch. Put

$$
 f(x)=\tfrac12[(1+x)\log(1+x)+(1-x)\log(1-x)].
$$

With mean input sign $\mu$, subtracting the marginal divergence from the conditional divergence gives information $E[f(5^{-k/2})-f(\mu 5^{-k/2})]$. The first expectation is below 0.01972 nats. The [fraction calculation](capacity.py) takes $f(1)=\log 2<0.694$ and for the remaining terms sums the first four powers of $q=5^{-k}$ in the even series. The tail is at most $q^5/[90(1-q)]$. The subtracted expectation is at least $\mu^2/54$ since $E[5^{-k}]=1/27$.

Add the separate bounds. Even ignoring the subtraction gives less than 2.37 nats in 120 comparisons. For twenty candidates the binary success bound uses
$p\log(20p)+(1-p)\log(20(1-p)/19)$, greater than 2.37 at 90%. Using each group's actual template biases gives less than 1.31 nats in all cases and less than 0.28 in the two specified directions. These lie below the binary bounds at 65% and 28% respectively. The [checks](test_field.py) verify the inequalities with rational arithmetic. A stronger location algorithm alone cannot overcome these limits.
