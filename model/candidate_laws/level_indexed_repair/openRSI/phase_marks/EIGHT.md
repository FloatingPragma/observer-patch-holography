# What do eight distinct readings tell us about the clock?

**2a · A conditional bound at arbitrary dates.** Observer 23 gives [eight different answers](../thermal/shells/NEXT_PAIR.md#what-23-records). If one passive detector answers with certainty, the duration $T$ from the first stop to the last and the mean excitation $E$ of the whole instrument obey

```math
 \frac{ET}{\pi\hbar}\ge\frac{49}{8}.
```

**Even a budget of 6.14 in these units forces all seven gaps to agree.** This is an implication for perfect discrimination. An earlier lemma divides by arbitrarily small differences of distinct gaps. For imperfect answers use a [different test](../thermal/shells/NOISY_PAIRS.md).

[Three observers and the last two waits](../thermal/shells/EIGHT_DATES.md) · [Integer check](eight.py) · [Fewer readings](SIX_READINGS.md) · [General bounds](MANY.md)

## Assumptions and sharp constants

Use identical copies of one undisturbed autonomous evolution with time-independent $H\ge E_0 I$ and finite $E=\langle H-E_0 I\rangle$. Include all power, control, timing, signals and memory used to generate the answers. Stop a copy at each reproducible date in one calibrated clock's units. Use one passive measurement with no extra information about the date. All answers must be certain and pairwise distinct. The same bounds hold whenever the sampled supports are pairwise orthogonal.

| Number of readings | Least $ET/(\pi\hbar)$ | If the gaps differ |
|---:|---:|---:|
| 7 | $36/7$ | $>5.16$ |
| 8 | $49/8$ | $>6.14$ |

The first row improves the margin for [seven dates](SEVEN.md). An additional distinguishable stop outside the window excludes equality. In particular W on the same 5007 preparations has **strictly** more than $49\pi\hbar/8$ on receipts 25 through 32 if its predictor also distinguishes 33 from all eight. The [later questions](SEVEN.md#the-extra-information-at-w) give these distinctions.

## From recorded answers to gaps

Distinct answers force orthogonal supports because an effect giving certainty on one support is zero on the other. Then $E>0$. Use $X=(H-E_0 I)/E$ in the initial spectral distribution, and measure each duration in units of $\hbar/E$. The overlap $F(v)=\langle e^{ivX}\rangle$ vanishes at every consecutive sum of gaps. Cancel the common earlier evolution, using a purification with an idle reference for mixed inputs.

Write $k=6$ or $7$ for the number of gaps. A run of $m$ equal gaps $l$ forces $l\ge m\pi/(m+1)$ by the [finite clock inequality](PERIOD.md#a-finite-word-fixes-three-minima). In particular when all gaps agree we obtain $k^2/(k+1)$ in the table's units. Equality requires uniform weights at the $k+1$ excitation energies $2\pi\hbar j/((k+1)\Delta)$, $0\le j\le k$, with $\Delta=T/k$. The interpolation inequality forces the nodes and the vanishing Fourier coefficients force the weights. The equal-amplitude preparation visits an orthonormal basis at these steps, so measuring in that basis attains the bound. This orbit already fills its cyclic span, even in the purification. A further orthogonal answer is impossible.

## Unequal gaps

Let $l$ be the shortest length, $j$ its multiplicity and $h$ the next larger length. Call any adjacent shortest and longer gaps a boundary pair. Each costs more than $2\pi$ by the [three-zero bound](SIX_GAPS.md#three-zeros-from-an-unequal-split). Anywhere in the list two different lengths sum to more than $16/3$ by the [two-zero bound](QUARTERS.md#two-distinct-zeros).

Suppose the total is at most $B\pi$, where $B$ is 5.16 or 6.14 respectively.

* **At most half shortest.** Remove a boundary pair. In the rest at most half are shortest, so the remaining sum is at least $(k-2)(l+h)/2$. Adding back the pair exceeds $B\pi$.
* **Four shortest out of seven.** With two disjoint boundary pairs the remaining lengths cost at least $2l+h$. The total exceeds $4\pi+16/3+\pi/2$. Otherwise all four shortest are consecutive at one end. One boundary pair, two further unequal pairs and a shortest cost more than $2\pi+32/3+4\pi/5$.
* **Two longer gaps.** Without disjoint boundary pairs both longer gaps are together at an end. The total exceeds $2\pi+16/3+(k-4)(k-2)\pi/(k-1)$. These placement claims follow because two overlapping boundaries alone would isolate a single gap of one kind. With disjoint pairs the total exceeds $4\pi+(k-4)l$. Two shortest are consecutive, sufficient for six gaps. Three consecutive suffice for seven.

This leaves two cases.

### Five shortest with no run of three

The runs have lengths 2, 2 and 1 in some order. Choose a longer gap $H'$ between two runs. Then $F$ vanishes at $l,2l,H'+l,H'+2l,H'+3l$. The two disjoint boundary pairs and the run bound imply

```math
 2\pi/3\le l<(6.14-4)\pi/3,\qquad
 7/4< 2\pi/l-1 < H'/l < (6.14-2)\pi/l-4 < 9/4.
```

The [five-zero certificate](SIX_READINGS.md#one-longer-gap-in-the-middle) gives $l>2.28$, a contradiction.

### Only one longer gap

There are at least three consecutive minima. Thus

```math
 3\pi/4\le l<(B-2)\pi/(k-2)<2.61,\qquad
 7/5<2\pi/l-1<h/l\le B\pi/l-(k-1)<11/5.
```

We have zeros at $l,2l,3l$ and $h+jl$ for $0\le j\le5$ by extending the single longer gap in either direction. Set $x=lX$, $y=(5h/l-7)x/4$, so $0\le y\le x$. Put

```math
 D=x+\frac{1}{1000}\sum_{i=1}^9(c_i\cos v_i+s_i\sin v_i).
```

| Angles in order | Cosine coefficients | Sine coefficients |
|---|---|---|
| $x,2x,3x$ | 730, 357, 95 | 1927, 818, 288 |
| $(7x+4y)/5+jx$ for $j=0,\ldots,5$ | 178, 358, 380, 278, 176, 96 | −31, 65, 154, 145, 43, −4 |

Every term after $x$ averages to zero. Yet $D>2.61$ throughout the sector, contradicting $\langle D\rangle=l$.

### Certificate for the last inequality

For $x\ge10$ use $D\ge x-6.123$. Elsewhere take vertices $(i,j)/24$ with $0\le j\le i\le240$ and cut each square along its rising diagonal. The [replay](eight.py) evaluates all 29,161 vertices. Every angle is at most 72. Evaluate the degree 280 Taylor polynomials with common denominator $120^{280}280!$, then round down to multiples of $10^{-12}$. Each sine or cosine error is below $2\cdot10^{-12}$ since $72^{281}/281!<10^{-12}$. The least rounded value is above 2.645 at $(41,0)/24$.

For an angle $a x+b y$ the range on a triangle is at most $(|a|+|b|)/24$. Expand about a point and average over its vertices with barycentric weights. Linear errors cancel and the variance of each angle is at most a quarter of the squared range. The sum of $(|c_i|+|s_i|)(|a_i|+|b_i|)^2/1000$ is below 51. Therefore $D>2.645-13\cdot10^{-12}-51/(8\cdot24^2)>2.61$.

Run `python3 -IBS eight.py` here for the two exceptional cases and all 188 nonconstant placements of shortest gaps.
