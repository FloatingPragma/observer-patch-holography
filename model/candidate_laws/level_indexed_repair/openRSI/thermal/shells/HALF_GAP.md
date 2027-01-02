# Can 23 tell whether the seventh launch is halfway?

**2a and 2b · OW-26/27 · bounded Level 202 opening 1486.** A freely evolving pilot at half the independently measured frequency of a two-energy detector makes opposite predictions for an exact midpoint and every sharp two-energy fit of [the 79 and 77 clock](RELAY_MARK.md). Even when the shift in fractional date tends to zero, the predicted phase difference stays at half a turn. The required frequencies then grow without bound.

[Native books](extra_ten.json.gz) · [Exact replay](half_gap.py) · [What the lags can change](SINGLE_LAGS.md)

## One local experiment

Use command **one**, route and shift zero, thresholds 113 and 118. At first clearance pay N each to 21 and 38, for N from 40 to 120 in steps of 20. Trial O ends the grant there. X also gives one to 10. Use each priority separately. At 23 mark the **completion of the payout** containing the jth payment to 40. Call that event $C_j$. The replay checks the payout sizes at j equal to 1, 4, 7, 10. They are 1, 1, 2, 1 on O and 1, 1, 1, 1 on X. Count the payment on the directed link. Its ordinal need never be given to the pilot.

On O separately test whether one fixed detector on copies of a freely evolving clock with two occupied energies gives those four answers. Require the [passive preparation](FIRST_PERIOD.md#which-time-comparison), reproducible stops, a common time-independent generator including its memory and power, and no arrival information at readout. Measure the angular gap $\omega$ independently by spectroscopy. Use a second transition with angular frequency $\omega/2$. The pilot is initially balanced between its two levels. The payout completion starts or stops the experiment. Neither the mark nor the receipt count advances the pilot.

Use identical copies on intervals $C_4$ to $C_7$ and $C_7$ to $C_{10}$. Let their durations be a and b. Measure the two complex phases $Z_a,Z_b$ by two quadratures on repeated preparations. For example, interference with a reference phase zero and another shifted by a quarter turn gives probabilities $(1+\cos\phi)/2,(1+\sin\phi)/2$ under the calibrated two-level readout. Subtract common offsets using a zero-duration comparison. Keep the phase reference fixed across both holds and record losses.

```math
Z_a\overline{Z_b}=\exp[i\omega(a-b)/2] .
```

If $C_7$ falls halfway, the product is **+1** at any common frequency. Use X as a control for that prediction under the timing model. No two-energy inference is drawn from the constant answers on X.

## Why every sharp fit of the second price gives minus one on O

In the [proposed dates](RELAY_MARK.md#hold-out-launch-7) put $D=(a+b)/2$, $\epsilon=(a-b)/(2D)$ and $g=\omega D/\pi$. In units of D the four stops relative to $C_4$ are $-\beta,0,1+\epsilon,2$. With $t=77/79$ the hypothesis gives $\beta=(3+2t)/(3+3t)=391/468$. The clock and the pilot must experience the same proper intervals. This does not assume a particular size of D.

Opposite sharp answers require orthogonal vectors. At two occupied energies a zero of the overlap requires equal weights and an odd multiple of half a turn. Thus

```math
g(1+\epsilon),\quad g(1-\epsilon),\quad g(\beta+1+\epsilon)
```

are odd integers. Adding the first two shows g is integral. Subtracting the first from the last gives $g\beta$ even. Hence g is divisible by **936**, so $g\epsilon$ is odd. The pilot product is $\exp(i\pi g\epsilon)=-1$. Equivalently the two sine quadratures must be opposite unit readings. Their signs need no prior choice of winding.

For example $g=936k$ and $\epsilon=1/(936k)$ suffice for every positive integer k. This includes the fractional displacement $1/1872$ at k equal to one. A pilot at the **full** detector frequency gives product +1 on every such fit. Frequency division is essential to this particular test. With the other price $t=19/20$, the ratio $98/117$ permits $g=117$ and either $\epsilon=0$ or $2/117$. Both give +1 even with the half-frequency pilot. A positive result alone cannot certify the midpoint.

## How much error can the test take?

Let each binary stop error be at most $e\le1/2$. Each opposite pair has overlap magnitude at most $2\sqrt{e(1-e)}$ by the [two detector effects](DARK_HOLDS.md#what-a-passive-clock-predicts). For arbitrary weights the squared overlap is at least the squared cosine of half the relative phase. Thus each of the three indices above lies within

```math
\alpha=2\arcsin(2\sqrt{e(1-e)})/\pi
```

of an odd integer. There is an integer m with $|g-m|\le\alpha$ from the first two. The half-difference of their nearest odd integers has parity opposite to m and lies within $\alpha$ of $g\epsilon$. Also $m\beta$ is within $(2+\beta)\alpha$ of an even integer. For the exact proposed ratio, if this last bound is below $1/468$, then $m\beta$ is even by the denominator. Hence m is even and $g\epsilon$ is within $\alpha$ of an odd integer. For uncertainty in $\beta$, include $|m|$ times the ratio error in the denominator test, using an independent upper bound on the winding.

Let the actual pilot frequency be $(1+r)\omega/2$. Budget $|r g\epsilon|\le z$ and bound each complex reading error by $\eta$ including drift and switching errors. The measured distance of the two phasors is at most $2\eta$ at a midpoint. On the even branch it is at least $2-\pi(\alpha+z)-2\eta$ by the chord bound. With $e=10^{-8}$ we have $\alpha\le0.0002$ by convexity of arcsine on the positive unit interval. With $z=0.01$ and $\eta=0.02$, the respective bounds are **0.04** and **above 1.92**. These are illustrative tolerances. In the example family $g\epsilon=1$ the common fractional detuning contributes just $|r|$. Independent differential drift over the two long phases can be much more serious.

The archived readings fix the four stop identities and sizes. They supply neither an isolated transition nor a spectroscopic frequency divider. A pilot driven by the proposed dates could produce either result by construction. Run **python3 -IBS half_gap.py** to check the records and finite arithmetic.
