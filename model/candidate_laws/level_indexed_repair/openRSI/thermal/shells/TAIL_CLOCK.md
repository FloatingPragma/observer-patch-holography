# Can the first six receipt gaps keep the later rhythm?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Observer 40 counts pilot cycles from receipt 1 to receipt 7 and compares the count with six times a proposed regular step tested on later receipts. Suppose six energies within the pilot's energy width carry at least 99.9% of the spectral probability at 23. With the tolerances below, the discrepancy including the error allowance must **exceed 0.409 turns**. Extending the test to receipt 33 raises this to **over 0.475 turns**. With exact readings, exact later intervals and full coverage the sharp minimum is **five sixths of a turn**.

[Payments and local answers](LAUNCH_CLOCK.md) · [One exceptional gap](TWO_GAPS.md) · [Stationary line](SOURCE_LINE.md) · [Native purchases](extra_ten.json.gz) · [Replay](tail_clock.py)

## A comparison within one purchase

Use preparation O at first clearance of command one, zero shift and route, thresholds 113 and 118. Give $N=20r$ units each to 21 and 38, $r\ge2$. At 23 read the number of issues in each completed payout containing a payment to 40. Each completion matches one receipt at 40 in order. Count locally from the purchase. The [size word](LAUNCH_CLOCK.md#why-the-words-continue) is `112111` followed by $r-1$ copies of `222111`. The two receipt priorities give the same word.

Choose $1\le q\le r-1$. For each $k=1,\ldots,q$ take five pairs, one for each $j=1,\ldots,5$.

```math
 i=\max(4,j+1),\qquad d=6k-j,\qquad (i,i+d).
```

The first answer is 1 and the second is 2. For $k=1$ the pairs are $(4,9),(4,8),(4,7),(5,7),(6,7)$. Reserve $(1,7)$ for the prediction. Its answers also differ.

* **At 23** take the [autonomous detector](TWO_GAPS.md#why-the-same-timing-rule-matters) on identically prepared, independently stopped copies. Use a single fixed passive measurement with error at most $e\le1/2$ at each reproducible completion date $t_i$ on 23's clock. Account for power, control, timing and memory in one time-independent generator. Require a single set of at most six energy values in an interval of width $B$ to carry probability at least $1-\eta$, $0\le\eta<1$. The remaining energies are unrestricted.
* **At 40** count continuous, unwrapped phase between the matching receipts, including fractional turns. Require a steady pilot from 23 at frequency $\nu>0$ with $h_{\rm P}\nu\ge B$, $h_{\rm P}=2\pi\hbar$. Keep it isolated or include its influence in the generator. Calibrate stationary transfer and both spectral edges independently. A single visible transition leaves the upper edge open.

Let $n_{il}$ be 40's measured cycles and certify a bound

```math
 \left|n_{il}-\nu(t_l-t_i)\right|\le E_{il}.
```

Under stationary conversion, a constant delay from **completion** to receipt and a constant pilot delay cancel in differences. The payment can be issued earlier in the payout. Include any variation in finishing, propagation and handling relative to the pilot. For example add the maximum change of relative delay in 40's seconds times the received frequency, both endpoint phase errors and an allowance for drift and missed turns. An unbounded cycle ambiguity leaves the test open.

Choose a positive number $p$ of pilot cycles per proposed step using the later comparison alone. Put $\Delta=p/\nu$ in 23's units. Require **each** selected later pair to satisfy

```math
 |n_{i,i+d}-dp|+E_{i,i+d}\le a .
```

Thus the error bound applies to the whole interval at each tested lag. No common time origin or known rate ratio is needed. With $a=0.01$ turns, $e=10^{-4}$ and $\eta=0.001$ the prediction is

| $q$ | Least native $N$ | Last receipt used | $\lvert n_{1,7}-6p\rvert+E_{1,7}$ must exceed |
|---:|---:|---:|---:|
| 1 | 40 | 9 | 0.409 turns |
| 2 | 60 | 15 | 0.450 turns |
| 3 | 80 | 21 | 0.464 turns |
| 4 | 100 | 27 | 0.471 turns |
| 5 | 120 | 33 | 0.475 turns |

An upper bound at or below the listed value excludes these premises together. The archive establishes the matching and the answers. The spectrum, measurement accuracies, pilot and elapsed intervals remain independent physical tests.

## Why the regular translates nearly return

Purify with an idle reference if needed. Retain the selected energies and normalize to a unit vector $\psi$. Write $F(t)$ for its overlap with its translate by $t$, and $U$ for evolution by $\Delta$. For different correct labels the [measurement bound](FOUR_CYCLES.md#why-the-unknown-spacings-are-constrained) gives full overlap at most $\delta=2\sqrt{e(1-e)}$ in modulus. Removing probability at most $\eta$ and normalizing gives at each actual mismatch

```math
 |F(t_l-t_i)|\le c=\min\left(1,\frac{\delta+\eta}{1-\eta}\right).
```

A date change $u$ moves a retained ray through angle at most $\pi B|u|/h_{\rm P}$. Center the energy interval and bound the real overlap below by the cosine of this angle up to $\pi/2$. Beyond that the ray angle is already at most $\pi/2$. The triangle inequality for the angle $\arccos|\langle v,w\rangle|$ between unit rays gives

```math
 |F((6k-j)\Delta)|\le b=\sin\left(\min\lbrace\pi/2,\arcsin c+\pi a\rbrace\right).
```

Define

```math
 m=\frac{1-5b}{6},\qquad g=\frac{10b^2}{1-4b}.
```

Use the result for $0\le b<(\sqrt{241}-9)/80$, so $0\le g<m$. The Gram matrix of translates 0 through 5 has least eigenvalue at least $1-5b$ by its row sums off the diagonal. Hence the retained orbit spans six dimensions and uses six distinct sampled phases. Each energy has normalized weight at least $m$. Indeed the sum of the six sample projectors has the same eigenvalues on this span and its diagonal in the energy basis is six times the weights.

The five translates 1 through 5 have least Gram eigenvalue at least $1-4b$. Project either translate 0 or translate $6k$ onto their span. The squared length is at most $5b^2/(1-4b)$ by the inverse Gram matrix and the five tested overlaps. The orthogonal remainder in the orbit span has dimension one. Its contribution to the overlap has modulus at least $1-g/2$, and the projected part contributes at most $g/2$. Thus

```math
 |F(6k\Delta)|\ge1-g,\qquad 1\le k\le q.
```

## What the longer intervals add

Let $x\in[0,\pi/2]$ be half the shorter angle between any two eigenphases of $U^6$. At power $k$, the two masses $m$ at these phases contribute modulus $2m|\cos(kx)|$. The remaining mass contributes at most $1-2m$. It follows that

```math
 \operatorname{dist}(kx,\pi\mathbb Z)\le
 \alpha=\arccos(1-g/(2m))<\pi/3 .
```

In fact $kx\le\alpha$ at every tested power. This holds at one, and each next step reaches at most $2\alpha<\pi-\alpha$. Hence $x\le\alpha/q$. Set $R=\sin\alpha/\sin(\alpha/q)$, taking $R=q$ at zero. Then $\sin(qx)\ge R\sin x$ since $y\cot y$ decreases on $(0,\pi)$. For energy weights $w_l$ and the corresponding pair angles $x_{lu}$,

```math
 1-|F(6k\Delta)|^2=4\sum_{l<u}w_lw_u\sin^2(kx_{lu}).
```

Compare $k=q$ with $k=1$ to obtain $|F(6\Delta)|\ge C=\sqrt{1-(2g-g^2)/R^2}$. Now use the actual mismatch at 1 and 7. The same angle bound forces

```math
 |n_{1,7}-6p|+E_{1,7}
 \ \ge\ \nu|t_7-t_1-6\Delta|
 \ \ge\ \frac{B}{h_{\rm P}}|t_7-t_1-6\Delta|
 \ \ge\ \frac{\arcsin C-\arcsin c}{\pi}.
```

The [reader](tail_clock.py) bounds the example using $\arcsin c<0.021022$, $b<0.052414$, $\alpha<0.539$ and rational Taylor bounds.

## The sharp exact comparison

With $a=e=\eta=0$ the angle argument gives half a turn. The answer labels sharpen it. The first five tested differences place 4 through 9 on a regular grid. These six samples form an orthonormal basis, and $U$ cycles them up to phase. In particular $U^6$ is scalar and the six sampled phases are equally spaced.

Sample 1 answers 1 with certainty, so it is orthogonal to samples 7, 8, 9 and lies in the span of samples 4, 5, 6. Its overlaps with its one-step and two-step translates vanish. If two or more coefficients were nonzero, the shift by the distance between their extreme slots would leave exactly one shared nonzero slot. Thus sample 1 equals a single slot up to phase. Sample 7 is one, two or three steps ahead.

Put $u=t_7-t_1-6\Delta$. Evolution by $u$ on sample 1 must therefore act up to phase as $U^l$ for some $l\in\lbrace1,2,3\rbrace$. This requires $u\ne0$. Every occupied component is nonzero. The relative phases for a power of $U$ are sixth roots of unity. Thus for each consecutive pair of distinct energies in increasing order, $(E_{j+1}-E_j)u/h_{\rm P}$ is a nonzero multiple of $1/6$. Summing the five absolute spacings gives

```math
 \frac{B}{h_{\rm P}}|u|\ge\frac56 .
```

**Equality.** Take six equally weighted energies $7j h_{\rm P}/(6\Delta)$ for $j=0,\ldots,5$. A step of $\Delta/7$ advances one orthogonal slot. Label slots 1 through 6 by `222111` and measure the corresponding grouped projections. Start at slot 6. In units of $\Delta/7$ take dates $0,4,7,22,29,36,43,\ldots$, continuing by sevens. All O answers and all the later intervals fit. Here $u=\Delta/7$, so a pilot at $B/h_{\rm P}$ with exact transfer attains the bound. The first three gaps are free in this test.

## A control with arbitrarily high harmonics

The [one-gap theorem](TWO_GAPS.md) excludes **certain** answers in O and X together for one common exceptional gap. X adds one unit at 10 and gives size word `112131` repeated. Even tiny positive read error changes that comparison if frequencies can be arbitrarily high.

Take $M=1+6m'$ with positive integer $m'$ and $x=2/M$. In both trials use regular gaps $\Delta$ except for $(1+x)\Delta$ after answer 2. Use six equal weights in each trial.

* In O multiply the energies $j h_{\rm P}/(6\Delta)$ by $M$. Start in slot 5 of `222111`. A regular step advances one slot modulo six. The exceptional step advances three. Every O answer is certain. The departure from six regular intervals in the first comparison is only $x\Delta$, yet $Bx\Delta/h_{\rm P}=5/3$.
* In X use the original energies and start at fractional slot $1-x$ of `112131`, obtained by evolving slot 1 back by $x\Delta$ in the preparation. From sample 3 onward every answer is certain. At the first two samples the error is at most the probability of missing the nominal slot. It satisfies

```math
 1-\left|\frac16\sum_{j=0}^5 e^{2\pi i jx/6}\right|^2
 \le \frac{35\pi^2x^2}{108}.
```

Indeed use $1-\cos y\le y^2/2$ on the difference of two independent uniform indices, each of variance $35/12$. Already $m'=60$ gives error below $10^{-4}$.

The two schedules respect the [payment order](TWO_GAPS.md#controls-and-the-price-of-equal-intervals) with a positive fixed delay shorter than any gap. The control keeps the normalized receipt intervals identical across preparations. The different spectral widths make the same small change in timing have different effects. A measured covering frequency makes this change visible in turns.

Run `python3 -IBS tail_clock.py` here for the native pairs, bounds and controls. These results concern the clock and payout detector. The [source inventory and geometry](SOURCE_LINE.md#a-local-inventory-in-units-of-the-same-line) still require independent evidence.
