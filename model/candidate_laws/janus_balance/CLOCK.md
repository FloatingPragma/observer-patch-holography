# Can the same two readings hide different event counts?

Yes. Two neighbours can give exactly the expected joint frequencies at every setting of a two-frequency test even though their detectors use different counts on $569/2625$ of the trials. A comparison at the **same** frequency separates this alternative on fresh books.

[Plan](CLOCK_PLAN.md) · [Janus Balance](README.md) · [Exact tests](test_clock.py)

This is an apparatus experiment on Janus Balance. The reference candidate is Janus. The final law remains open. The count here is a count of received negative decisions. It says nothing about the duration of a gap between them.

## 1 · How the two turns arise

Use the [six changes of question](DERIVATION.md). They preserve the answer labels. A change at port $i$ acts on an outlet's response vector by $b\mapsto 2u_i(u_i\cdot b)-b$. A **word** lists successive changes. No angular frequency enters the code.

* Detector A uses port 0 and word $(0,1)$.
* Detector B uses port 4 and word $(0,1,4,5)$.

These roles and choices of words are supplied. For each new negative decision from the source a detector advances its setting by one word. An appointment $t$ starts the detector $t$ inverse words back. The two tags on a detector always keep their original port $q$. If the last product was $w$, the input to the next service is $w u_q$. The new product $w'$ therefore gives

$$
\mathbb E[ww'\mid w,N=n]=u_q^\top R^{n-t}u_q
$$

for the rotation $R$ of its word. This cancels the last sign without access to the private input. Only the displayed comparison is grouped. All the intermediate replies remain in the journal.

Let $\alpha,\beta$ be the principal angles. Summing $u_i^\top R u_i$ over the six axes gives twice the trace. The [exact trace test](test_clock.py) gives $\cos\alpha=-3/5$ and $\cos\beta=-23/25$. No fit uses an observed frequency. For $k=n-t$ the two means are

$$
A(k)=\cos(k\alpha),\qquad B(k)=d+(1-d)\cos(k\beta),
\qquad d=(100-44\sqrt5)/240 .
$$

Indeed the squared axial projection is the constant term of this cosine. It is zero on the first port. The second port gives $B(1)=(-15-44\sqrt5)/125$ by the switch calculation, fixing $d$. The [enumeration](test_clock.py) checks both old signs and both channels at offsets from $-5$ to $5$. The response matrix uses the recurrence $C_{k+1}=2C_1C_k-C_{k-1}$.

**The ratio is irrational.** The unit phases are $(-3+4i)/5$ and $(-23+4i\sqrt6)/25$. They lie in distinct quadratic fields whose intersection is rational. Neither is a root of unity since twice its cosine is rational but nonintegral. A rational ratio of angles would make nonzero integer powers coincide, giving a rational unit phase, necessarily $1$ or $-1$. This is impossible. In contrast, the word $(0,1,4,9)$ has cosine $-7/25=\cos(2\alpha)$. Four distinct port labels alone do not ensure independent frequencies.

An indefinite exact recurrence like $A(k)$ requires more than a finite stationary stochastic register with no further inputs except the repeated event. Otherwise the expected output would have the form $p^\top K^k f$ for some finite stochastic matrix $K$. Its characteristic polynomial annihilates the sequence by Cayley–Hamilton, so the two distinct exponential modes require eigenvalues $\exp(\pm i\alpha)$. For an eigenvector at modulus one, a component of maximal absolute value forces all successors of positive probability to have that same modulus and the phase multiplied by the eigenvalue. Following a path to a repeated index makes the eigenvalue a root of unity. This contradicts the angle calculation. The switch can keep the growing word or its exact currents. On a bounded book a finite table also suffices.

## 2a · Predict an event distribution

In the [experiment](clock.py) a source has two neighbours, one of each kind. Group $(0,5,2)$, for instance, uses home 0 as the source, home 5 as A and home 2 as B. The [plan](CLOCK_PLAN.md) lists six disjoint groups, two per appointment. Responses at the last service use the five source decisions already delivered. Each source receives the two detector replies by final delivery. Read only the two successive decision products $X,Y$ on those detector channels, withholding every source page, input, ticket and individual previous sign. The reader also measures $XY$. The conditional joint law given a common count $n$ has three moments

$$
A(n-t),\quad B(n-t),\quad A(n-t)B(n-t).
$$

This factorization uses fresh independent detector tickets. Under independent uniform requests, a request and its opposite cancel the expected product for every previous input. The source's negative decisions are independent fair bits. Repeating the opening request instead preserves the first product by sharp reset. The first preparation thus gives the binomial distribution on five decisions. The second gives probability one half at each endpoint. Both have mean $5/2$. These predictions enter the checks, never the fit.

The [reader](fringe.py) stacks the three moments at appointments 1 and 2 as a six by six matrix with columns indexed by $n=0,\ldots,5$. Eliminate the last probability by normalization. Exact elimination on the five remaining columns of differences gives rank five. [Tests](test_clock.py) invert each point distribution. One appointment contributes only three moments, and two appointments without the products give only four. Neither determines the five free probabilities. Any nonzero kernel direction about an interior distribution gives indistinguishable alternatives.

**Held comparison.** Use 512 complete 20-home books for each preparation. Every appointment pools two groups, giving 1,024 samples. Fit by least squares with total probability one. Keep signed estimation error, including negative values. Reserve appointment 4 and the six independently counted source frequencies in those two groups. Here are the estimates and the direct checks from the [receipts](clock.json), rounded to three decimals.

| Preparation | Comparison | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---:|---:|---:|---:|---:|---:|
| Independent | Estimated | .075 | .146 | .308 | .310 | .119 | .042 |
| Independent | Counted | .031 | .147 | .316 | .333 | .143 | .029 |
| Repeat | Estimated | .520 | −.025 | −.028 | .023 | .023 | .487 |
| Repeat | Counted | .485 | 0 | 0 | 0 | 0 | .515 |

| Preparation | Predicted $X,Y,XY$ at 4 | Received $X,Y,XY$ at 4 |
|---|---|---|
| Independent | −.105, −.040, .205 | −.063, −.018, .193 |
| Repeat | −.736, −.467, .329 | −.734, −.461, .285 |

For each preparation use $\epsilon=\sqrt{\log(30/0.05)/(2\cdot1024)}$ for six held frequencies and $2\epsilon$ for nine sign means, by Hoeffding and a union bound. The simultaneous coverage is at least 95 percent per preparation under independent ideal draws. Propagate absolute coefficients through each linear forecast and add the held radius. The probability comparison radii range from .168 to .266 and the moment radii from .264 to .355. All nine comparisons pass in each preparation. Swapping the two preparations fails six of nine checks in each direction using those same thresholds. These estimates concern repeated preparations. Four possible sign pairs cannot identify six counts on a single trial.

## 2b · Even all mixed comparisons can miss a difference

The [common random time theorem](../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean#L63) assumes one random time and two vanishing mean phase defects. Its conclusion does not establish that the instruments share a time. In the first experiment the same delivered count drives both detectors by construction. Could an observer infer that fact from the two sign products alone?

Give the two instruments counts $i,j$ with the same binomial marginals as above. Start with a common count. For each pair $a,5-a$ move equal probability $x_a$ from each of the two diagonal cells to the two off-diagonal ones. Each marginal stays fixed. The change of the joint moment at independent appointments $s,t$ is

$$
-\sum_{a=0}^2 x_a [A(a-s)-A(5-a-s)][B(a-t)-B(5-a-t)].
$$

Put $r=5-2a$. The cosine difference formula makes the bracket product a common function of $s,t$ times
$\sin(r\alpha/2)\sin(r\beta/2)$. Dividing by the nonzero factor at $r=1$, the three coefficients in order $a=0,1,2$ are

$$
-6479/15625,\qquad 21/125,\qquad 1.
$$

They follow from $\sin(3x)/\sin x=1+2\cos(2x)$ and $\sin(5x)/\sin x=4\cos^2(2x)+2\cos(2x)-1$. Thus
$x_0=1/32$, $x_1=6479/84000$, $x_2=0$ preserve the entire mixed comparison. The two means and the joint moment determine both binary outputs jointly. Even adding the two fresh fair orientation sublabels leaves the tie intact. This is a statement about the selected products. Earlier replies, the individual signs used to form those products and other couplings of the detectors have not been equated.

**Sharp bound with known marginals and all offsets.** The fraction $2\sum x_a=569/2625$ is the largest possible under this comparison. To see why, first recover the expectation of the product of the two cosines centred at $5/2$. Each centred cosine is a linear combination of its offsets 0 and 1, with the known constant removed for B. Hence this expectation is fixed by the mixed measurements including independent offsets. At distances $r/2$ from the centre, for $r=1,3,5$, the centred cosines divided by their respective positive half-angle cosines have values

$$
1,\quad 2c-1,\quad 4c^2-2c-1
$$

with $c=\cos\alpha$ or $\cos\beta$. Both increase strictly in the order $3,1,5$. Equality with the common-count coupling therefore forces equal distances. Indeed, any crossing of two unequal distances could be uncrossed to increase the product expectation by the moved mass times the two positive gaps. With equal distance marginals the unique ordered coupling matches them. The only possible changes are now the symmetric swaps above. A tie requires $(21/125)x_1+x_2=(6479/15625)x_0$. To maximize their sum, use all $1/32$ available at the endpoints and put the compensation into $x_1$, the smaller positive coefficient. This stays below its capacity $5/32$ and attains the stated bound. With fewer offsets or unknown marginals the alternatives may be wider.

## 2a · A comparison that breaks the tie

Run **B on both neighbours** at appointment 2. In the [rival apparatus](matched.py), the second neighbour uses its delivered prefix. At each receipt it flips to the complementary count of that prefix at 0 or 5 negatives, and at 1 or 4 when its independent opening index is below 6479 out of 13125. The first neighbour always uses the ordinary count. The settings keep the same output tags. The difference in the two predicted product means is now

$$
\sum_{a=0}^2 x_a [B(a-2)-B(5-a-2)]^2=0.231773\ldots .
$$

The [fresh receipts](matched.json) include 512 complete books per arm and six disjoint groups per book. The two forecasts were fixed before this run. The simultaneous 95 percent radius for the two means is $\sqrt{2\log(80)/3072}=0.053413$ rounded up.

| Detector pair | Predicted product | Recorded product |
|---|---:|---:|
| Shared count | .792464 | .801432 |
| Rival | .560691 | .550130 |

Both reject the opposite forecast. The independence assumption is conditional on the source reports and control index. The test compares two specified apparatuses. The rival changes the readout of delivered messages. It leaves the source itself unchanged.

**An exact equality test without supplied marginals.** Use A on both sides, with the count distribution held fixed across appointments. Let $M_{st}$ be the product mean at offsets $s,t$ in $\{0,1\}$. With $c=\cos\alpha$,

$$
\frac{M_{00}+M_{11}-c(M_{01}+M_{10})}{1-c^2}
=\mathbb E\cos(\alpha(i-j)).
$$

This is the cosine subtraction formula, using conditional independence. It equals one exactly for a shared integer count since $\exp(i\alpha)$ has infinite order. On counts 0 to 5 the smallest nonzero defect is $1-\cos(3\alpha)=0.064$. Divide a valid upper bound on the defect by this gap to bound the mismatch probability on that domain. [All 36 pairs](test_clock.py) satisfy the identity. This last result is an exact calculation. The B experiment above does not measure those four A products.

## Limits

These detectors change because a neighbour sent a recorded decision. Neither their operation nor the measured counts respond to how long the service waited. Stretching all waits while preserving the ordered deliveries gives exactly the same probabilities. An equally spaced clock and a nonlinear reassignment of durations therefore remain tied. Independently calibrated delays, a modular reference obtained from the same measured field and a source-dependent change in such a clock remain open. No mass or frequency in seconds follows.

Run the [package tests](README.md#replay) to regenerate the two book receipts, including the atlas hash, preparation, indexed tickets and per-arm book digests. The replay recalculates settings from the delivered prefixes and checks every reply. No count from the source is supplied to the estimator.
