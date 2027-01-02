# One of six fringe measurements must show almost no contrast

**2a and 2b · OW-26/27 · [PC-015017](https://github.com/OpenRSI-Foundation/physics-commons/issues/15826).** Seven preparations allow a joint test of a stationary geometry and local clock interference. In the specified frequency windows **at least one of six normalized squared contrasts must fall below $2.42\times10^{-9}$**. Even with an error of 0.0007 in the relation between squared rates, one must fall below 0.001. Each laboratory needs only its own frequency reference. With no frequency limits a separate exact test excludes two free three-level copies of the sector dials.

[Measured counts](crossed.json.gz) · [Their recovery](CROSSED.md) · [Exact arithmetic](six_fringes.py) · [Calibration of the fringe measurement](../../clock/VISIBILITY.md)

## Three equalities at 21

Use bounded Level 202 opening 1486, command, shift and route zero, thresholds 113 and 118. Grant once after first clearance and clear on each fresh copy. Keep the priorities separate. The seven purchases were selected from the archive to make the contrast prediction strong. No physical clock or optical data were used. Read L, R and C at 19, 40 and 21.

| Trial | Grants at 3, 10, 8, 23 | L | R | C |
|---|---|---:|---:|---:|
| 0 | 84, 636, 21, 299 | 108 | 300 | 234 |
| 1 | 196, 444, 49, 351 | 132 | 300 | 261 |
| 2 | 280, 280, 84, 396 | 156 | 300 | 288 |
| 3 | 240, 240, 150, 410 | 180 | 300 | 315 |
| 4 | 108, 372, 27, 533 | 108 | 372 | 261 |
| 5 | 200, 200, 60, 580 | 132 | 372 | 288 |
| 6 | 160, 160, 126, 594 | 156 | 372 | 315 |

Assume squared proper durations of the matched intervals are proportional to separate positive responses $U(L),V(R),W(C)$, allowing any common multiplier per trial. Require the [stationary rank bound](SEPARATE.md#a-test-with-three-purchases), U strictly increasing and $V(372)\ne V(300)$. The two endpoint rows are independent, hence $W=aU+bV$. Both coefficients are nonzero by the three repetitions of C and positivity. Those repetitions give

```math
a[U(132)-U(108)]=a[U(156)-U(132)]=a[U(180)-U(156)]=b[V(372)-V(300)].
```

So on trials 0 through 3 the four squared ratios of proper times $T_{19}/T_{40}$ form a nonconstant arithmetic progression. This needs no common clock formula or choice of the [two offsets](SEPARATE.md). In the fixed static band it predicts the same progression for squared [arrival to emission interval ratios and bearing sine ratios](TWO_SIGHTS.md) on light trains from 40 to 19. Use accessible paths, equal stationary delays within each train and calibrated frames. Repeat each comparison on the span used for the clocks. The matched cuts are an experimental requirement. The last receipts at different stations can be separated by unknown waits.

## Free three-level clocks with no frequency restriction

On the first four trials both stations return to their original sector modulo three. At each station test one autonomous three-dimensional clock with a fixed Hamiltonian across trials. On fresh copies stop it at both matched cuts and at two intervening receipts, one in each other sector. Demand a fixed detector within each trial that reads the sector with certainty, given only the stopped clock. Keep storage, drives, receipt triggers and intermediate measurements out of the free interval. In particular, test the actual cuts even if the native dial has kept its reading since the last receipt.

By the [three-ray argument](RETURN_SECTORS.md) each duration is an integer multiple of the inverse of any one nonzero transition frequency at its station. Dividing each duration ratio by the first gives four rational numbers. Their squares would form a nonconstant arithmetic progression. This contradicts [Fermat's theorem on four squares, proof by van der Poorten](https://arxiv.org/pdf/0712.3850). Three alone would permit $49^2,61^2,71^2$ at the level of this arithmetic test. This exclusion applies to a proposed free realization. The [actual dial](../../../SPEC.md#observer-notebooks-and-agreement) advances on receipts.

## A different test with finite resolution

Use any fixed two-level transition at each station with frequency $\nu_i$ in cycles per proper time. No sector readout is assumed. On trials 0, 1 and 3 at both stations, split paths locally with a balanced internal superposition, let the clock run on one path over the matched exposure and store it coherently on the other. Recombine without reading the internal clock. Compare spatial contrast with a nonzero, matched equal-evolution reference. Tracing over the clock gives normalized squared contrast

```math
W_i^{\rm fringe}=\left|(1+e^{2\pi i Y_i})/2\right|^2=\cos^2(\pi Y_i),\qquad Y_i=\nu_i T_i .
```

Check the balanced preparation, storage, external overlap, differential frequency shifts and lost trials [independently](../../clock/VISIBILITY.md). This is a local duration test. The stationary interpretation uses the comparison between laboratories. A classical source of random phases can imitate a single contrast.

**Independent input.** Verify that $Y_{19}$ lies within half a turn of $n_j=36+8j$ on trial j, and $Y_{40}$ within half a turn of 100. These proposed windows center on one turn per three receipts. Bound missed cycles with independent phase tracking or spectroscopy and duration bounds. Never deduce the window from the fringe itself.

Write $q_j=(Y_{19}/Y_{40})^2$. The unknown frequency ratio rescales the whole progression by one constant. Thus $2q_0+q_3-3q_1=0$. If all six deviations from the window centers are at most d then

```math
2q_0+q_3-3q_1\ \ge\ f(d) =\frac{2(36-d)^2+(60-d)^2}{(100+d)^2}-3\frac{(44+d)^2}{(100-d)^2}.
```

This decreases strictly on $[0,1/2]$. Its zero lies between 0.49998437 and 0.49998438. At least one reading departs from its integer center by more than 0.49998437 turns. The remaining distance to a half-integer gives the stated contrast bound by $\sin^2 x\le x^2$. Even allowing an absolute residual up to 0.0007 in these units forces a deviation above 0.49 and squared contrast below 0.001. Include all reference and readout errors before comparing simultaneous lower bounds with the threshold.

**Sharpness for the ratios.** At the root take $q_0,q_3$ at the lower ends of their intervals, $q_1$ at the upper end, and interpolate $q_2$. The reader checks this falls inside its allowed interval as well. Every intermediate ratio is attainable by continuously varying the two positive durations within their windows. The line is proportional to $L+x$ with $-69\lt x\lt -68$, so even the full panel permits this shift with $y=0$ and suitable gains.

For an algebraic stationary control put $t=(L+x)/R$ and fix $0\lt \eta\lt \min t$ on this finite menu. Choose $\lambda=0$, $M=(t-\eta)/(2t-\eta)$ in arbitrary length units. For weight $a(L+x)+bR$ take radius $2(\eta a+b)/(\eta a+2b)$. Substitution gives

```math
F^2=\frac{\eta(at+b)}{(\eta a+b)(2t-\eta)}>0 .
```

Thus all four weights follow up to fixed gains and common scale. This constructs lapse ratios only. It supplies no measured radius, independent mass or optical path.

**Why the frequency windows matter.** Without them choose $Y_{40}$ to be an arbitrarily large integer on each trial with $\sqrt{q_j}Y_{40}$ arbitrarily close to an integer. For rational ratios use multiples of the denominator. For irrational ratios take differences between two of the first $m+1$ multiples whose fractional parts occupy one of the same m equal bins and let m grow. The arbitrary common duration scale permits these choices. All six contrasts can approach one.

Run **python3 -IBS six_fringes.py** here. The records establish the count equalities. The matched physical durations, frequency windows and interferometer remain to be tested.
