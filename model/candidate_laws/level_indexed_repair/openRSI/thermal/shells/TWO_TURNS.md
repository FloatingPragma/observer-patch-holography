# How much of the spectrum must a two-turn line miss?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Suppose that during either interval below 40 counts at most two cycles of a steady reference from 23. If 23 can give the four different answers with certainty, **every energy interval of width $h_{\rm P}\nu$ misses at least one seventh of the occupied spectral probability** of the autonomous apparatus. Here $\nu$ is the reference frequency at 23. With error at most one in ten thousand per answer the missed fraction still exceeds 13%. The gaps between answers can be unequal.

## The comparison

Use [the 28 trials](LOCAL_PAST.md#what-is-inside-the-comparison) separately. After first clearance of command one, zero shift and route, thresholds 113 and 118, give 21 and 38 equal amounts of 40 or 60. Include the original purchase, the five one-unit variations at 40 and the simultaneous one-unit variation at 10, with both priorities. At 23 ask for the last two signed entries at each indicated end of a completed local update. Count ends and receipts from the purchase.

| 40's enclosing receipts | Four ends at 23 | Record |
|---|---|---|
| 1 to 2 | 3, 4, 5, 6 | [First gap](FIRST_GAP.md) |
| 4 to 6 | 21, 22, 23, 24 | [Four readings](FOUR_CYCLES.md) |

The [replay](two_turns.py) checks the four distinct answers and their two causal boundaries in each row. Use one row at a time. The following physical comparisons are additional premises.

* **At 23** use reproducibly stopped copies of one preparation, one time-independent generator covering power, control, timing and memory, and one fixed passive detector. Keep the pilot isolated or account for it in the generator. Supply no date, stop index or external command. Require probability at least $1-e$ of the correct answer at **each** stop. Use energy in units conjugate to 23's proper time.
* **At 40** use [stationary transfer](SOURCE_LINE.md#count-cycles-before-either-release) of a continuous pilot with fixed propagation and handling delay. Require the matched causal enclosure in this description. Over its own duration $V$, 40 counts $n=\nu_{40}V\ge\nu T$ cycles including fractional endpoints, where $T$ is the span of the four stops at 23. Use an upper bound $n\le2$ including uncertainties.

Let $\eta$ be the spectral probability outside any chosen closed interval of width $h_{\rm P}\nu$, with $h_{\rm P}=2\pi\hbar$. Then for $0\le e\le10^{-4}$,

```math
 \boxed{\displaystyle \eta\ge\frac{7-62.08\sqrt e-42e}{49}.}
```

| Maximum $e$ | Required $\eta$ |
|---:|---:|
| 0 | at least $1/7$ |
| $10^{-8}$ | above 0.14273 |
| $10^{-6}$ | above 0.14158 |
| $10^{-4}$ | above 0.13010 |

An independent spectral measurement covering 87% in one such interval at 23 and an upper count of two at 40 would therefore reject this joint calibration at $e\le10^{-4}$. Keep the pilot, preparation, apparatus and error allowances fixed. With both rows on the same autonomous orbit and detector, [one short count and exact answers force strictly more than one seventh](#both-windows-on-one-orbit). Never add the two missed fractions.

The records establish neither count. They also give no measurement of the spectral tail or of how much energy it carries. A [source comparison](SOURCE_LINE.md#a-local-inventory-in-units-of-the-same-line) still needs the independent inventory and geometry.

## A cosine bound at arbitrary dates

Write the three gaps as $a,b,c$ in units of $T/3$, so $a+b+c=3$. For spectral energy $E$ and chosen band center $E_*$ put

```math
 z=\frac{|E-E_*|T}{3\hbar},\qquad m=\frac{2\pi}{3},\qquad
 \rho=\Pr(z>m)\le\eta .
```

Indeed the proposed band lies within $z\le\pi\nu T/3\le m$. Denote $C(v)=\cos(vz)$. For any pair of stops $i<j$ let $v_{ij}$ be their separation in the same gap units. Then $\mathbb E C(v_{ij})$ is the real overlap of the two translated preparations after shifting the generator by $E_*$. A purification with an idle reference suffices for mixed preparations. Each absolute overlap is at most $\delta=2\sqrt{e(1-e)}$ by [the two-outcome comparison](FOUR_CYCLES.md#why-the-unknown-spacings-are-constrained).

If any gap $d\le3/4$, use $H=(7/2)C(d)+C(3)$. On $0\le z\le m$ set $x=\cos(3z/4)\ge0$. Then

```math
 H-1\ge x(7/2-8x+8x^3)\ge0
```

since $8x(1-x^2)\le16/(3\sqrt3)$. Elsewhere $H\ge-9/2$. Hence $\rho\ge(1-9\delta/2)/(11/2)>1/7$ throughout the stated error range.

Suppose now all gaps exceed $3/4$. The comparison polynomial is

```math
 H_0=\tfrac94 C(1)-2C(2)+C(3),\qquad
 H_0-\tfrac78=4(\cos z+\tfrac12)(\cos z-\tfrac34)^2\ge0
 \quad(0\le z\le m).
```

We give a sum $H$ of **available** pair cosines satisfying $H\ge H_0$ on this interval. In both cases the absolute weights sum to $21/4$, so $H\ge-21/4$ everywhere.

**An outer gap is at most one.** Put $d=\min(a,c)=1-p$ and take $H=(9/4)C(d)-2C(3-d)+C(3)$. The difference is

```math
 H-H_0=2\sin(pz/2)
 \left[\tfrac94\sin((1-p/2)z)+2\sin((2+p/2)z)\right].
```

The sum of the two sines in brackets before weighting is $2\sin(3z/2)\cos((1+p)z/2)\ge0$ since $0\le p<1/4$. This leaves at least $\tfrac12\sin(pz/2)\sin((1-p/2)z)$ for the difference.

**Both outer gaps exceed one.** Write $a=1+d_1$, $c=1+d_2$, $b=1-q$ with $d_1+d_2=q<1/4$. Use $H=(9/4)C(b)-C(3-a)-C(3-c)+C(3)$. The derivative of $C(\sqrt r)$ in $r$ is $-(z^2/2)\operatorname{sinc}(z\sqrt r)$, with $\operatorname{sinc}(x)=\sin(x)/x$ extended at zero. For $0\le r\le1$ the sinc factor is at least $\operatorname{sinc}z$. For $1\le r\le4$ it is at most $\operatorname{sinc}z$ since sinc decreases up to $\pi$ and stays nonpositive from $\pi$ to $4\pi/3$. Integrating gives

```math
 H-H_0\ge
 \frac{z^2}{2}\operatorname{sinc}z
 \left[\tfrac94(2q-q^2)-4q+d_1^2+d_2^2\right]
 \ge\frac{z^2}{2}\operatorname{sinc}z\,\frac q{16}.
```

## How the four error budgets enter

For real weights $w_{ij}$ write $H=\sum_{i<j}w_{ij}C(v_{ij})$ and extend the weights symmetrically with zero diagonal. Set $N_i=(\sum_j w_{ij}^2)^{1/2}$ and $S=\sum_i N_i$. Then

```math
 \mathbb E H\le S\sqrt e+e\sum_{i<j}|w_{ij}|.
```

To see this, split each translated vector into outcome components using the square roots of the fixed measurement effects. The map into their direct sum preserves overlaps. Call the four correct labels $1,\ldots,4$ in date order. For the pair $i,j$, the absolute contribution in label $j$ is at most the norm of vector $i$ in that label. Sum with weights over $j\ne i$. Those squared norms sum to at most $e$, so Cauchy–Schwarz gives $N_i\sqrt e$. This accounts for both endpoint labels when summed over $i$. On all remaining labels the two restricted norms are at most $\sqrt e$ each.

For the outer-gap choice $S=(\sqrt{97}+\sqrt{145})/4+\sqrt5$. For the middle-gap choice $S=\sqrt{97}/2+2\sqrt2$. Both are below 7.76. Thus

```math
 \tfrac78-\tfrac{49}8\rho\le\mathbb E H\le7.76\sqrt e+\tfrac{21}4 e ,
```

which proves the finite bound.

## Equality and the leading loss with read error

For a single four-answer test let $\eta_*(e)$ be the infimum over apparatus, gaps and bands with $\nu T\le2$ and the stated accuracy. This optimization concerns just the four answers and the duration constraint. It imposes no further readings or source model. At $\nu T=2$ take equal gaps. Choose symmetric phases $\pm z$ about the band center with the following **total** weights for each pair.

| $z$ | $m$ | $\theta=\arccos(3/4)$ | $\pi$ |
|---|---:|---:|---:|
| Probability | $2/5$ | $16/35$ | $1/7$ |

The first three complex moments vanish. Use a pure superposition with these energy probabilities and a fixed projection onto the four orthogonal samples, completing the measurement arbitrarily on the complement. An overall energy shift makes the generator nonnegative. Only the $\pi$ pair lies outside the band, so $\eta_*(0)=1/7$.

For $j=1,2$ put

```math
 K_j=\tfrac25 m\sin(jm)+\tfrac{16}{35}\theta\sin(j\theta),\qquad
 D=-K_2/K_1,\qquad B=\tfrac34-\tfrac23D,\qquad A=B+D .
```

Here $K_1>0$, $0.42128764<D<0.42128765$ and $0<B<A$. The sharp expansion is

```math
 \eta_*(e)=\tfrac17-\kappa\sqrt e+o(\sqrt e),\qquad
 \kappa=\frac{16}{49}\left(\sqrt{A^2+2}+\sqrt{A^2+B^2+1}\right),
 \qquad 1.00897109<\kappa<1.00897110 .
```

### Why unequal gaps cannot do better to first order

Write $t=\sqrt e\to0$. It suffices to consider trials with $\eta\le1/7$. The finite bound forces $\rho\to1/7$. In the following integrals use the original probability measure, without renormalizing on the indicated set. The total-span moment gives

```math
 \int_{z\le m}z^2\ge\tfrac29(1-2\rho-\delta)
```

by $1-\cos3z\le9z^2/2$. The right side stays positive. For either choice of $H$ the integrated excess over $H_0$ inside is $O(t)$ since $\mathbb EH=O(t)$ and the combined floor $7/8-49\rho/8$ is nonnegative.

In the outer-gap case the sine product bounds $H-H_0$ below by a positive constant times $pz^2$, uniformly on $[0,m]$. Hence $p=O(t)$. If $b=1-q<1$ too, replace just $C(d)$ by $C(b)$ in $H$. This still uses available pairs, has the same absolute weight sum and expectation $O(t)$. Its excess over $H_0$ is at least $(c_1q-c_2p)z^2$ for fixed $c_1,c_2>0$. Indeed the single-gap gain follows by integrating the sinc derivative as above, and $|C(2+p)-C(2)|\le(2+p)pz^2$. Integration gives $q=O(t)$. In the other case of two long outer gaps the displayed $q/16$ estimate gives this directly. Since the three gaps sum to three, all differ from one by $O(t)$.

For the original choices of $H$ we also have $\int_{z\le m}(H_0-7/8)=O(t)$ and $\int_{z>m}(H+21/4)=O(t)$. The latter includes the nonnegative term $1+C(3)$. Thus the measures on $[0,m]$ converge weakly to the first two entries of the table. Indeed any subsequential limit on this compact interval is supported on $m,\theta$ by the cubic identity. Its mass is $6/7$, and its $C(3)$ integral is $1/7$ since the outside contributes $-1/7$ in the limit. These determine both weights uniquely.

Now weight the three singles $A,B,A$, both doubles $-1$ and the total $+1$. This gives $H_0$ at equal gaps since $2A+B=9/4$. For gaps $1+u,1-u-v,1+v$ the integrated first variation inside is

```math
 (u+v)\left[-(A-B)K_1-K_2+o(1)\right]=o(t).
```

The Taylor remainder is $O(t^2)$ there because $z$ is bounded. Outside, use only the unchanged lower bound $-21/4$. The detector inequality with $S=2\sqrt{A^2+2}+2\sqrt{A^2+B^2+1}$ proves the claimed lower expansion. This argument permits arbitrarily distant tail energies.

### Matching the slope with a fixed measurement

Keep those last weights. For a prescribed small $t$ form four real unit columns $M_i$ with entries

```math
 M_{ii}=\sqrt{1-t^2},\qquad M_{ji}=t\,w_{ij}/N_i\quad(j\ne i).
```

The coordinate measurement has error exactly $t^2$ at every stop. Their Gram matrix is invariant under reversing the four dates, and the weighted sum of its off-diagonal entries counted once is $St+O(t^2)$.

Realize the same Gram matrix by common autonomous evolution. Use gaps $1+u,1-2u,1+u$ and the three symmetric phase pairs in the table. Vary the middle angle to $\theta+\lambda$ and vary two weights independently, fixing the third by normalization. For pairs $(1,2),(2,3),(1,3),(1,4)$ set the cosine moments at $1+u,1-2u,2-u,3$ equal to the corresponding column overlaps. Reversal supplies the other two equations. At $t=0$ the table solves them. The Jacobian of the four equations in $u,\lambda$ and the two weights is invertible.

* Subtracting the second equation from the first gives derivative $-3K_1\ne0$ in $u$ and zero in the remaining variables.
* With $u$ fixed at zero, the three moments and normalization test all polynomials of degree at most three in $\cos z$. Evaluations at the three different nodes and the derivative at the middle one are independent. A cubic annihilated by all four would have four zeros counted with multiplicity. The angle derivative carries a nonzero factor $-(16/35)\sin\theta$.

The implicit function theorem therefore gives exact solutions with positive weights and gaps, changing by $O(t)$. Equal Gram matrices give an isometry of the two spans, so a single fixed measurement realizes the four columns on the orbit. The cosine sum at the $\pi$ pair is $-21/4+O(t^2)$ since all its frequency derivatives vanish there at equal gaps. Inside, the integrated first variation from the dates cancels as above. Moving the middle node costs only $O(t^2)$ by the double zero of the cubic. Thus $7/8-49\eta/8=St+O(t^2)$, attaining the slope.

If the causal enclosure requires $\nu T<2$ strictly, move the endpoint node $m$ inward by an arbitrarily small amount and shrink the band to end at that node. The same invertible Jacobian permits this additional parameter. Taking the displacement to zero at zero error, or of order $t^2$ for positive error, preserves the zero-error infimum and the leading slope.

## Both windows on one orbit

At zero error **$\eta=1/7$ is impossible if the detector ever gives a fifth distinct answer with certainty on the same orbit**. It suffices that one of the two phase counts be at most two. End 3 reads $(38,40)$ or $(40,38)$. End 21 reads $(10,38)$, $(38,10)$ or $(-10,38)$. The replay checks that the first pair of each row is absent from the other four answers on every trial. Neither a date nor a pilot reading for that extra answer is needed.

Indeed the stability proof applies to a fixed exact trial by taking $t\downarrow0$ as an error allowance. Equality forces mass $16/35$ at $z=\theta$. These are at most two actual energies since $z$ has not been reduced modulo a turn. At one energy the weight $p$ is at least $8/35$. Project the purified preparation onto that eigenspace and normalize the result to a unit vector. Its squared overlap with every translate is $p$, even with degeneracy. The five different certain answers require five orthogonal translates. Bessel's inequality would give $1\ge5p\ge8/7$.

**Control with a free wait.** For just these eight questions with the two duration bounds and no upper bound between windows, the same zero-error infimum and small-error slope persist. Start with the one-window construction, displacing the endpoint inward by $\epsilon>0$. In units of one third of the common span, choose the band half-width in phase to be $m-\epsilon/2$. Repeat the same four dates after a large translation. For each of the at most sixteen distinct positive cross-window separations $L$ add an independent equal superposition of two levels with phases $\pm\pi/(2L)$ per time unit. Sum the generators. Each cross overlap now has a factor $\cos(\pi/2)=0$. Choose the translation so large that the sum of the added half-widths is below $\epsilon/2$. No mass changes sides of the band. An overall energy shift and corresponding band shift allow nonnegative levels.

The two spans of sampled vectors are orthogonal. On the first span compress the original measurement tensored with identity on the added factors. This preserves the four success probabilities. Use its translate under the common evolution on the second span, assigning the second row's labels. Take their direct sum, grouping outcomes with the same signed pair and completing the measurement on the complement. This gives one fixed measurement with no external date. Taking $\epsilon\to0$ at zero error, or $\epsilon=t^2$ at small positive error, gives the claimed control. It leaves other answers, any tighter timing constraints and the physical pilot untested.

Run `python3 -IBS two_turns.py` here to check the signed records, enclosures, equality law and rational bounds for both error estimates.
