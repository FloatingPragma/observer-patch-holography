# Geometry from one receiver comparing two replayed words

**2a · D needs no coordinates to make this measurement.** It reports a return or a miss after two replayed lists of visits and one of four random intermediate operations. A separate clock counts written records on trials with a fair release. Together they give an operational comparison between two settings at a chosen service separation. A [second detector](SCALAR.md) counts how many attempts it takes to get one net return. At positive drift its mean yields the spacelike conformal scalar kernel on this chart.

**2b · What the pair measurements resolve.** Three independent spatial directions are necessary for their Euclidean angular Gram representation. Adding a service comparison gives a de Sitter representation with three space dimensions and one time dimension. [The working screen](DEPTH.md) in this experiment is the section with one sign mean zero. Eight finite signed displacements agree with what that section predicts given separately supplied depth labels. Neither the choice of section nor the matching of these service intervals to free light travel follows from the archived history.

[Plan and follow-ups](PLAN.md) · [Operations](experiment.py) · [Counts](receipt.json) · [Analysis](read.py) · [Tests](test_return.py)

## A return measurement with no bearing setting

Use Reciprocal Seam v5, [Holographic World](../../../../../../openwave/world/README.md), job `20261216-v5-r13952-02`, seed 2026120202, shot 0, fork 204. The [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. D, B, A, C, X, Z, U, T have numbers 1600534000 plus 782, 777, 730, 731, 728, 776, 729, 550. Use the same odd launch and eight recorded programmes as the [transpose comparison](../transpose/README.md). The archive fixes the starting record and generator. These counts are grouped simulated follow-ups on matched fresh copies. All frequency denominators are after successful setup and encoding. The receipt keeps the failures.

Launch the negative DB sign, run pilot $j$, make a uniform choice between the empty word, the second-index swap, its sign reversal and their product. Apply the fixed 16-swap list $J$, then read the visit list of pilot $i$ **in reverse order**. Ask only whether D holds the return. Denote its probability by $c_{ij}$. Also run the same word twice without the randomizer and call the probability $d_i$.

For verification, write $v_i$ for the four complex amplitudes on the odd code after one word. The column starts on the first basis vector. Each elementary turn is symmetric. The D probability is half the squared modulus of $v_i^t J(I\otimes P)v_j$, including the factor for the one seat of DB. The four operators $P$ are orthogonal in trace inner product with squared norm 2. From their explicit action they form the Pauli average. Writing $M_i=(I+u_i\cdot\sigma)/2$ for the first-index sign statistics, averaging over the second index gives $M_j\otimes I/2$. The antisymmetric flip on the first index sends the transposed sign table to $I-M_i$. Consequently
$$
 c_{ij}=\tfrac14\operatorname{Tr}((I-M_i)M_j)=\frac{1-u_i\cdot u_j}{8},
 \qquad
 d_i=\frac{1-|u_i|^2}{2}=4c_{ii}.
$$
The second identity is the [determinant return](../transpose/README.md). The eight earlier angular histograms independently check all 36 dot products. They do not enter the decoder. Omitting the randomizer in the cross question changes the inferred dot products by as much as 3.00 and can give a value outside the unit ball.

## Written clock and pair geometry

On D's [first-delivery comparison](../../skyflight/README.md) record a tick on a new record high of independent fair ranks among consecutive misses. Stop at success and reset the record high. For a general success probability $p$ the number of misses has law $p(1-p)^n$. Conditional on $n$ the ranks are in uniform permutation order. The ranks of successive arrivals among the first $j$ are independent and uniform on $1,\ldots,j$. The generating function of the tick count $L$ is therefore
$$
 \mathbb E[z^L]=p\sum_{n\ge0}(1-p)^n
 \frac{z(z+1)\cdots(z+n-1)}{n!}=p^{1-z}.
$$
It is Poisson with mean $-\log p$. Independent services add their means. For a specified interval let $q$ be the probability of **no written ticks** and use $t=-\log q$ as its statistical duration. One and two fair services give observed $q=.49999634,.25000321$. No global clock or simultaneous initialization is used.

At each such tick, independently retain it on a [disagreement stop](../transpose/README.md) for pilot $i$. This further operation would give Poisson mean $\sqrt{d_i}t$ by thinning. The ratio to the central pilot is $s_i=\sqrt{2d_i}$. This is the same relative rate as the independent [A,C clock](../../skytime/README.md). The pair experiment measures the factors separately. It does not claim a thinning history archived on D.

For two interior settings, [the optical distance](../../sky/METRIC.md#two-independent-readings-of-the-proposed-radial-coordinate) has $\cosh D_{ij}=4c_{ij}/\sqrt{d_i d_j}$. In the chart where a null comparison has duration $D_{ij}$ the dimensionless interval function is
$$
 Z_{ij}(t)=1-8c_{ij}+\sqrt{d_i d_j}(q+1/q).
$$
A null interval has $Z=1$, a spacelike pair has $Z<1$. Use the order of D's two labels for the time orientation. The comparison depends only on whether the endpoint statistics and chosen separation are compatible. It does not establish physical communication between reconstructed endpoints.

Indeed the map $X=(s\sinh t,u,s\cosh t)$ into signature $(-++++)$ has $X\cdot X=1$ and $X_i\cdot X_j=Z_{ij}$. Its metric in units $a$ is
$$
 -s^2 dt^2 + \frac{dr^2}{1-r^2}+r^2 d\Omega^2,\qquad r=|u| .
$$
It gives the [same local spatial ruler and lapse](../coincidence/PROOF.md) at zero drive. A central null survey out to duration $t$ reaches $r=\tanh t$. This is the radius reached by a search. The observations contain no increasing distance between the same free neighbours. Replacing the clock by $ct$ for $c>0$ inside the cosh preserves the signature. A clock comparison with actual transits is needed to fix the optical interpretation.

## Finite check without a fitted coordinate list

Use the seven interior pilots in stored order and the empty polar word as the horizon control. On the pole $s=0$ by preparation. The measured upper bound is .00930. It is excluded from the interior divisions. Form the matrix $1-8c_{ij}$ with no prior dot products. Three anchors (0,1,5) give eigenvalues .31742, .77622 and .87433 with a perturbation bound of .00104. Thus two Euclidean directions cannot realize these data. The six remaining off-diagonal comparisons between nonanchors have maximum prediction error .000089.

For all seven settings at zero, one and two service intervals form the 21-by-21 matrix of $Z$. Take the centre (3) at the first two clock labels and the three anchors above at the first label. Its five-by-five matrix has eigenvalues $(-.28271,.26847,.52457,.83203,3.65775)$, each stable to .00229. The ambient negative and four positive directions are required within this bilinear representation. Restricting to unit norm removes one positive direction in the tangent space. The other 120 off-diagonal entries have maximum error .000127, at most .029 times their corresponding comparison bounds. These entries reuse pilot and clock counts. They are dependent checks. Population identities give exact rank. Finite interval agreement by itself gives consistency and the lower rank bounds only. At one service all 21 distinct pairs are on the spacelike side. At two services 10 are on that side and 11 on the timelike side.

For an estimated anchor matrix $B$ and columns $C$ to other labels use $X=B^{-1}C$. The predicted block is $X^\top B X$. Let $H,D$ bound the entry errors of $B,C$. Use the Frobenius norm of $H$ for the spectral perturbation and subtract it from the smallest absolute eigenvalue to get $g>0$. Expanding the true Schur complement at $X$ gives error bounded entrywise by
$$
 D^\top|X|+|X|^\top D+|X|^\top H|X|
 +\big[\| (D+H|X|)_i\|\| (D+H|X|)_j\|/g\big]_{ij}.
$$
The last term bounds the remaining quadratic form in the inverse true anchor. Add the observed entry's own error. Use Hoeffding half-width $\sqrt{32/(2N)}+2\,10^{-10}$ for each retained frequency, then propagate endpoints. The [script](read.py) adds $10^{-12}$ to the final prediction bound for floating-point arithmetic. The grouped counts use $2^{34}$ proposals per pairing, seed 202612171612. Fewer than 200 frequencies including sign controls give a sampling exception below $400 e^{-32}$ in the independent-trial model. The service comparisons count no-tick events after exact reduction to success on the first attempt. A literal $2^{18}$ services check the tick histogram. No event list of length $2^{34}$ is inferred.
