# Can 233 date a stop without counting full turns?

**2a and 2b · bounded Level 202 · q97.** The [one-stop control](../STOP.md) leaves two possible dates for 233's receipt 4 while every other date, the entire payment record and the three launch sectors agree. A phase comparison can distinguish those two dates even when the probe's winding is unknown. It needs **exactly 91 parallel uses** in the probe model below.

There can also be many more than two dates. At a fixed period of the three-level clock we bound their number and give an infinite family attaining the bound on the same signed books. For that family we give the exact cost of reading the date with a phase probe. The probe, coherent preparation, measurement and frequency calibration are supplied. The books establish the matched events and orders.

[Signed records](../../CLOCK.md#what-was-measured) · [Clock proof](../LAUNCH.md) · [Integer witnesses](limits.csv) · [Exact replay](check.py)

## One preparation for the two dates

Use the two moved purchases after 18's credit 57, seed 1477, both receiving priorities at 27. At 233 count receipts after the cut. Measure the fraction

$$
f = \frac{[3,4]_{233}}{[3,5]_{233}}.
$$

Start a two-level probe at close 3. It gains a constant relative phase per unit of elapsed time. The independent endpoint calibration on matched copies gives $\eta$ **modulo one turn** between closes 3 and 5. The actual advance is $\eta+w$ turns for an unknown integer $w$. Stop the prepared probes at close 4. Use $q$ identical copies in parallel with a common rate, arbitrary coherent inputs, an optional idle memory and one final measurement. The only dependence on $f$ comes from the phase $\theta=f(\eta+w)$ acquired by each excited level. The decoder has no winding input and must work for every integer $w$.

Set $\eta=1/18$, the fractional part of the [earlier proposal](../STOP.md#an-extra-local-test). Prepare the equal superposition of all 91 probes in the lower level and all 91 in the upper level. At the middle close the relative phase in turns is

| Proposed $f$ | $91\theta$ modulo one |
|---|---|
| $5/7$ | $65/18\bmod 1=11/18$ |
| $8/13$ | $56/18\bmod 1=1/9$ |

The difference is a half turn for every winding. The two outputs are orthogonal. A measurement in their basis reports the date. With an endpoint calibration error of magnitude at most $\delta$ turns, the phase error in this comparison is at most $65\delta$ turns. For $65\delta\le 1/2$ the wrong-answer probability is at most $\sin^2(65\pi\delta)$ under this error alone.

**Why 91 is necessary.** Purify any input by adding idle memory. For two candidate phases differing by $x$ turns, the overlap of the pure outputs is
$$
\sum_{\ell=0}^q p_\ell e^{2\pi i\ell x},
$$
where $p_\ell$ is the input weight of the subspace with $\ell$ excited probes. Perfect discrimination requires this overlap to vanish. Even with the same winding for both candidates, the differences $(9/91)(\eta+w)$ give 91 distinct points on the unit circle. A nonzero polynomial of degree below 91 cannot vanish on them all. Its value at one here is one. The bound applies to the stated parallel use of one frequency. A freely specified larger energy gap changes the resource being counted.

## How many possible stops can the other dates leave?

Use the [uninterrupted three-level test](../LAUNCH.md#why-an-arbitrary-three-level-clock-obeys-the-bound) with all three launches and exact answers. Keep the four normalized gaps the same between A and B in each account. The directed delays repeat within a purchase and can differ between purchases. Write $R=[3,5]_{233}/10$, $K=[3,4]_{233}/R$ and $Q=[5,6]_{233}/R$. The clock has projective period $30R/m$, meaning that after this interval every vector returns up to the same phase. Fix this clock and all dates except the fourth close.

The four successive gaps in units of $10R/m$ are positive integers $(a,i,m-i,b)$, all of one nonzero residue modulo three. In particular $f=i/m$ and $Q=10b/m$. The [middle-stop inequalities](../LAUNCH.md#why-the-middle-stop-matters) give $Q-90<K<Q-84$. Thus
$$
i=b-9m+3h,\qquad 0<h<m/5,\qquad h\in\mathbb Z.
$$

At most $\lfloor(m-1)/5\rfloor$ dates remain. This also bounds their span as a fraction of the whole interval by **strictly less than $3/5$**. The clock's frequency span is at least $m/15$ turns per round. An independent upper bound on that span would bound the number of dates.

## Sharpness on both purchases

For any integer $j\ge0$ put $m=15j+7$ and $N=3j+1$. The bound gives $N$ dates. All $N$ can occur with the **same values on every other dated entry** of each fixed book, and the same clock and measurement. In units of $10R/m$ the gaps are
$$
(36j+17,\quad 3j+5+3r,\quad 12j+2-3r,\quad 138j+65),
\qquad r=0,\ldots,3j.
$$

Every multiplier is two modulo three. The [three Fourier sectors](../LAUNCH.md#why-an-arbitrary-three-level-clock-obeys-the-bound) therefore give all five answers, with span $m/15$. The earliest and latest fractions are separated by $9j/m$, approaching $3/5$.

Here are the certificates. Normalize each assignment to the same round before combining it. The table gives gaps in units of $10R$.

| Assignment | Gaps | Weight numerator |
|---|---|---:|
| Weak early | $(12,1,4,46)/5$ | $15j-5r$ |
| Weak late | $(12,4,1,46)/5$ | $5r$ |
| Strict centre | $(17,5,2,65)/7$ | $7$ |

The [weak delay list](limits.csv) uses one for unlisted delays and two for a round. Allow ties only in these weak certificates. The late book moves just the fourth close by six rounds. The incoming delay from 280 rises by six rounds and the outgoing delay to 186 falls by six. The replay constructs the two books together, sharing every other entry. For the strict centre use the [equal-flight assignment](../flight/ring.csv) at the first clock minimum. Divide the weights by $m$ and add the three assignments. The positive share of the centre gives strict inequalities throughout. All the equations are linear and the first two weights have constant sum. Every flight on the [six-contact loop](../flight/README.md) still has the same duration, now $7R/(64m)$.

**Example.** At $j=1$ the possible fractions are $8/22$, $11/22$, $14/22$, $17/22$. Any exact extra record separating them must have four mutually distinguishable values. For the whole family this elementary information bound is $N$ values. It counts only how many answers an additional instrument must deliver.

## Exact probe cost for those $N$ dates

For $N>1$ the minimum number of parallel uses in the stated model, allowing the endpoint phase to be chosen, is
$$
q=m(N-1).
$$

**Attainment.** Choose $\eta=1/(3N)$. Superpose one normalized vector from each excitation number $0,m,\ldots,(N-1)m$ with equal amplitude. The phase at excitation number $tm$ is $t(3j+5+3r)(\eta+w)$ turns. Drop integer turns and subtract the known phase at $r=0$. What remains is $tr/N$ turns. The $N$ outputs are orthogonal Fourier vectors. This gives four answers with 66 uses in the example. For $N=1$ no probe is needed.

**Necessity.** The last allowed numerator $i_*=12j+5$ is coprime to $m$ because $5(m-i_*)-m=3$ and $m$ is coprime to three. Compare this last date with the date $h$ steps earlier for each $1\le h<N$. The decoder is fixed for all windings. Consequently the output for the earlier date with winding zero must be orthogonal to the last date's output for **every** possible winding. Each comparison requires the overlap polynomial to vanish at phase differences
$$
3h\eta/m + k/m,\qquad k=0,\ldots,m-1.
$$
The last date's windings cover this full list modulo one. Taking the discrete Fourier transform over $k$ separates excitation numbers by residue modulo $m$. For each residue $s$ it gives
$$
\sum_t p_{s+mt}\,e^{2\pi i t\,3h\eta}=0
\quad(1\le h<N).
$$
In any nonempty residue, the $N$ vectors with entries $\sqrt{p_{s+mt}}e^{2\pi i t\,3r\eta}$ for $0\le r<N$ are therefore nonzero and mutually orthogonal. At least $N$ excitation numbers spaced by multiples of $m$ occur. Their span is at least $m(N-1)$.

## No fixed batch gives uniform precision without a rate bound

Even allowing errors, a fixed number $q$ of uses cannot give the fraction within 0.04 with success uniformly above one half on the unbounded family. Take the earliest and latest dates. Their separation tends to $3/5$, but for **one common winding** their single-probe phase difference can be within $7/(2m)$ turns of an integer. Indeed the winding changes the difference by $9j/m$ and $\gcd(9j,m)$ divides 7 because $m=15j+7$ is prime to three. This gives a grid of spacing at most $7/m$, whatever endpoint phase was chosen.

For that winding the two pure output vectors differ in norm by at most $7\pi q/m$, by bounding the phase change in each excitation subspace. The difference of probabilities for any one effect is at most twice that norm by Cauchy–Schwarz. A uniform success of $1/2+\epsilon$ on disjoint error intervals would require a probability difference of at least $2\epsilon$. This fails for sufficiently large $j$. The result concerns a decoder given only the calibrated fractional phase and the common records. An independently unwrapped frequency or a new exchange could change the comparison.

Run `python3 -IBS check.py` here. The replay constructs the assignments from both signed archives at both priorities, enumerates the two-date phase differences and checks examples of the family. The algebra proves the statements for arbitrary $j$. None of the phase preparations has been derived from the payment process.
