# Can the four stocks tell an observer their temperature?

**The released vacancy and lower can weigh an internal energy difference. A common temperature requires more information.** The five observers infer a difference of **0.9517–0.9724 exchange units** from the motion of these two labels. The held contact meter reads 0.962078–0.962094. Three temperature readings on the same release disagree. They agree after a monitored preparation, and changing the monitor changes the temperature.

[Simulated counts](readings.json) · [Replay](measure.py) · [Independent tests](test_balance.py) · [Lean identities](Balance.lean) · [Source and held contact](../../README.md) · [Local record experiment](../DESIGN.md)

Use the [ten preparations and finite release](../../RELEASE.md) at face 0 of the fully enrolled Level 4 sphere. The replay verifies the wiring archive and manifest of 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. The new trials are simulated comparisons. The supplied symmetric colours, minimum fields, c5 choice and exchange calibration are unchanged.

## One orientation, three lines

Owners 0, 256, 512, 768 and 1024 report where the vacancy and the lower ended. Observer 0 records $Z=+1$ if the lower lies two positions after the vacancy and $-1$ if three. Give every other outcome zero mean using a fair sign. No terminal return to the field vacuum is required. Run every contact for total exposures $u=1/2,2,3$ on the [exchange hand](../../../README.md#what-is-measured-and-what-is-supplied), each with $2^{32}$ intervening field comparisons as in the release.

* First read just the orientation before release and average the product with the terminal sign. This gives $C$. The opening instrument must preserve coherence among placements of the same orientation.
* On other copies supply the two opening phase choices $(I\pm iZ)/\sqrt2$ and average the terminal sign. Take half the difference, positive choice first, to get $R$. These are preparation controls. Neither control acts during release.

Write $B$ for the reduced generator after subtracting 52. It connects only opposite orientations. Thus $ZBZ=-B$ and $Z(u)Z=e^{2iuB}$. Expanding the opening projectors and phase choices gives
$$
 C=\tfrac12\langle\{Z(u),Z\}\rangle=\sum_k p_k\cos(g_k u),
 \qquad R=\tfrac i2\langle[Z(u),Z]\rangle=\sum_k w_k\sin(g_k u).
$$
For $k=0,1,2$ the gaps are $g_k=|F_4+F_1e^{2\pi ik/5}|$, with multiplicities $d=(1,2,2)$. Only the unit-write calibration enters the decoder, using $F_4=F_1^{16}$. The three exposures give two invertible three-by-three systems. The lower and upper weights are $(p_k\pm w_k)/2$. This identity holds for arbitrary preparations, including ones with changing local occupation. The mean internal shift is $-\sum_k g_k w_k/2$. Subtracting the shifts for $(L_0\pm R_0)/\sqrt2$ gives the work comparison above.

For a stationary thermal reference, opposite transition weights on each line must give the same $\beta_k=\log[(p_k+w_k)/(p_k-w_k)]/g_k$. Each orientation transition has unit strength in both directions. Agreement on these three lines alone would leave the relative weights *between* lines undetermined.

| Opening | Gap 1.960 | Gap 1.586 | Gap 0.607 |
|---|---:|---:|---:|
| Uniform random sharp word | −0.027 to 0.027 | −0.019 to 0.019 | −0.022 to 0.022 |
| Positive local pair | >2.21 | 1.34–1.45 | 0.83–0.89 |
| Sign from a parity report | >1.91 | 1.31–1.42 | 1.00–1.06 |
| Short monitoring | 0.46–0.54 | 0.47–0.53 | 0.47–0.53 |
| Long monitoring | 0.94–1.06 | 0.96–1.04 | 0.96–1.04 |

These are inverse exchange units. Reversing the local phase reverses all three signs. The parity preparation chooses one of ten neighboring pairs uniformly. On a fresh positive pair read the connecting contact. Use its even or odd outcome to prepare a positive or negative pair on another copy. Since the mean sign is $F_q$, averaging gives $(I-B)/10$, exactly stationary under $B$. It has the same sharp word probabilities as the uniform opening and quite different thermometry.

## Why waiting does not reconcile the three readings

For any incoherent mixture of sharp words or superpositions on one neighboring pair at a time, including unequal amplitudes and arbitrary phase, $p_k=d_k/5$. Indeed the angular projector $\Pi_k$ sums the two orientations without mixing them. Each diagonal is $d_k/5$. A common thermal reference would instead give $p_k/d_k$ proportional to $\cosh(\beta g_k/2)$. Two distinct gaps force $\beta=0$.

Even the three individual line ratios cannot share a nonzero slope in this family. The quantity $g_k w_k/p_k=-2\operatorname{tr}(\rho\Pi_k B)/p_k$ is affine in $\cos(2\pi k/5)$ since each selected edge has just the direct and the adjacent angular term. Summing opposite angular signs cancels the sine. This makes the quantity affine in $x=g_k^2$. A positive common slope would give $\sqrt{x}\tanh(\beta\sqrt{x}/2)$, strictly concave for $x>0$. Its derivative is $\beta/4$ times $\tanh(y)/y+\operatorname{sech}^2 y$ at $y=\beta\sqrt{x}/2$. Both terms strictly decrease, the first being the average of the second on $[0,y]$. A negative slope reverses the curvature. Three distinct points cannot agree. Free evolution under $B$ preserves all six weights, even at random ages. This exact argument covers the reduced release. The finite comparison below addresses the indicated programs only.

## A way to prepare a common slope

Start each trial with a uniform random sharp word. At each of the five rim contacts supply a coherent choice between waiting and one booked full exchange, with exchange arm weight $h/2$. Retain the original detector port on recombination. The full exchange at exposure $\pi$ is the dressed swap $S_e$ since the load term is a multiple of eight. The retained operator is
$$
 (1-h/2)I+(h/2)S_e=I-hP_e,\qquad P_e=(I-S_e)/2 .
$$
Park the field within a pass, then advance c2 once. Repeat $N=2^{32}$ times with $h=t/N$ and $t=1/4$ or $1/2$. Record how often **every** port returned. Use those trials for the separate release measurements. The coherent arm, precision and retention rule are supplied apparatus.

In the ten-word comparison $J^\dagger\sum_e P_e J=2I+B$. There are four changing contacts per word on the rim and one quiet colour pair. The finite bound below gives the retained amplitude $e^{-t(2I+B)}$ to stated accuracy. Squaring it on the uniform input gives a common slope $\beta=2t$ across *all* levels without assigning any spectral populations. The retained fraction
$$
 r(\beta)=e^{-2\beta}\sum_k d_k\cosh(\beta g_k/2)/5
$$
is strictly decreasing. From that fraction alone, 39.03% and 16.98%, the observer predicts $\beta$ in 0.49986–0.50014 and 0.99954–1.00046. All held lines agree. On this reduced reference the [Gibbs ledger](../../../../../../../../../Lean/Thermodynamics/GibbsReferenceEnergyIdentification.lean) gives $\delta S=\beta\,\delta\langle B\rangle$ for trace-preserving variations. This concerns the coherent ten-word algebra. A grouped detector record can have a different entropy derivative.

## Finite errors and scope

Apply the [release correction and telescoping identity](../../RELEASE.md) to the contractions $F=D\prod_e(I-hP_e)$ and $U=e^{-h(2I+B)}$ with the same relative field step $D$. The one-step residual after subtracting $-hDA$ for $A=(I-JJ^\dagger)\sum_e P_e J$ has norm at most $(10+9/2)h^2$. The five factors contribute $0+1+2+3+4$ by telescoping the preceding contractions. The reduced exponential contributes $3^2/2$. Only the five swaps with coefficient $1/2$ contribute to $A$. Each obeys the same photon tail and phase separation. Hence $\|A_{\rm high}\|\le 2.5/50000$, and the low-angle corrector has norm at most $2.5h/0.0014<1800h$. With $\|F-D\|\le5h$ and $\|I-U\|\le3h$ the full amplitude error is bounded by
$$
 \epsilon=t(2.5/50000)+h[1800(2+8t)+14.5t].
$$
This is below 0.0000263. The retained probability changes by at most $2\epsilon$. Purify the random input. Projecting its ideal output perpendicular to the actual normalized output bounds their conditional trace distance by $\epsilon/\sqrt r$.

Counts use $2^{38}$ virtual binary samples per bank at the reduced predictions. They simulate detector resolution. The replay propagates the finite-law error analytically. For each mean allow twice the sum of the conditional and release distances, the simultaneous count allowance and $u\,\delta g$. Here $\delta g\le0.000131$ follows from the unit meter and the derivative bound 17. The retained fraction allows $\delta g/2$ since $\beta\le1$. The decoder uses absolute inverse matrices for the error radii. The count events and prior calibration together cover at least 98% by the union bound. Numerical reporting uses a further $10^{-9}$ allowance. Lean checks the retained log ratio, equal-weight obstruction, energy identity and budget algebra. The physical and operator estimates above are mathematical arguments.

Thus the reduced free law can preserve different references. These tests identify no autonomous finite temperature, proper-time conversion, physical rest mass or exterior acceleration. The scope excludes other reservoirs and unrestricted late evolution outside the ten-word comparison.

From RER run

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.balance.measure --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/resonant/modular/balance
~~~
