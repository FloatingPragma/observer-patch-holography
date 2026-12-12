# Can an electric force weigh the same charge?

**The nine receivers recover a signed band parameter of 0.04100 to 0.04235 from positions alone.** At unit gain this is also the interval for the upper-band inertia in guide units. The detector input is one simulated arrival histogram after 21 comparisons. Reversing the voltage reverses the drift. A sharp launch at the centre or a record of the starting position reverses its sign again at the same voltage.

The [apparatus replay](force.py) uses the [zero-field birth and loading](NATIVE_ARM.md) on owners 10 and 11 of `20261203-electric-seams-v1`, Level 4, seed 2026120113. The manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The unit is fixed by the neutral exchange and the continuing clock at 10 with $h=1/3$. The birth, enrollment and sharp write are original. Reproduce the apparatus on replicas. Accept both sharp assignments by transferring the lower to 10 or waiting one comparison. Use either upper singles or vacancies on the other mobile sites. The [extra load meter](LINE_IDENTITY.md) is off.

## Write the force with a real transfer

Use the ordered path 10, 11, 9, 262, 263, 261, 269, 266, 313. Add the enrolled edges 50–51 and 314–317 to the tree. Place one colour at each of 51 and 317 before the initial service. Both new links start with zero field. Keep other exits closed. The loaded arm contains uppers at 50 and 314.

* For positive slope, transpose 317 and 50 along 317, 314, 315, the reversed mobile path, 57, 62, 50. Traverse the route and retrace all but the last edge.
* For negative slope, transpose 51 and 314 along 51, 50, 62, 57, the forward mobile path, 315, 314.
* For zero slope wait the same 27 comparisons.

The [independent replay](test_force.py) includes the reciprocal electric write and free step at every booking. The lower is sharp during switching. Each forward cut of the mobile path shifts by $s=+1,-1,0$ third, respectively. All mobile labels return before release. When the lower moves from position $j$ to $j+1$, changing the prefix by $s$ adds $6s/36=s/6$ to its work. This directly calibrates a linear potential with slope $F=s/6$. The force points toward decreasing potential. The slope is measured per ordered contact. No background voltage phase is applied to the wavefunction by hand.

## Launch at rest with the field on

Let $X_{jj}=j-4$, $\Gamma_{jj}=(-1)^j$, $j=0,\ldots,8$, and let $A$ be path adjacency. With the [endpoint treatment](BAND_EDGE.md) the unit-gain simultaneous operator after subtracting a scalar is
$$
H=-A/2+M\Gamma+FX.
$$
The measurement estimates $M$ on $[-1/8,1/8]$. This range contains the integer two-cut settings with prefix between zero and three thirds. Rapid phase aliases outside the bracket need other delays. The initial word $r$ on the five even sites has alternating amplitudes $(-1)^{j/2}/\sqrt5$. It has zero current and would remain stationary at zero voltage.

Use five coherent controller alternatives for the five destinations. From 10 move right to site eight, then back as far as the selected site. Pad with local holds so that each route spends exactly two comparisons at **every** site. This takes 18 comparisons. The full electric phase is identical on each route even during a nonzero bias. Select the alternating Fourier hand using controller coefficients $(-1)^k$ on paths $k=0,\ldots,4$ before the uniform read. Each of the five outcomes has probability $1/5$. Retain the other four as failures. No record can reveal the route before recombination. This procedure supplies a coherent selector and only full charged swaps and waits on the mobile path.

Dwell with all eight material exchanges on. Read the one negative charge by the calibrated path cuts and score its index minus four. A held control starts sharply at position four. Another reads the starting address of $r$ and then forgets it. This keeps all five probabilities and removes their coherence.

## Why the drift measures the stagger

Write $K=-A/2$ and $H_0=K+M\Gamma$. Since $Kr=0$ and $Xr$ is also supported on even sites, $KXr$ has four odd amplitudes of magnitude $1/\sqrt5$. Thus
$$
\langle Xr,(H_0-M)^3 Xr\rangle=-2M\|KXr\|^2=-8M/5.
$$
The first nonzero term in $\langle X(t)\rangle$ is $-2FM t^4/15$. Odd derivatives vanish for the real input and operator. The second derivative vanishes because the double commutator with $X$ on the hopping term connects opposite parities. At order four reflection leaves the terms linear and cubic in $F$. The cubic term has only one hop and vanishes on the even support. Expanding the linear term in the eigenbasis of $H_0$ gives the fourth derivative equal to $2F$ times the displayed third moment. [Direct rational commutators](test_force_inverse.py)

The detector uses the full time evolution at $t=7$. The [inverse](force_inverse.py) encloses the map $M\mapsto\langle X(7)\rangle$ for $F=1/6$ with a grid of spacing $1/1536$. At every node, integer powers through order 70 give the evolved vector. Since $7\|H\|\le301/24$, the real-spectrum Taylor remainder has norm at most $(301/24)^{71}/71!$, and the expectation error is below $10^{-22}$. Reflection reverses $F$ and $X$. Conjugating by $\Gamma$ and reversing the sign of the generator reverses $M$ and $F$ while retaining all position probabilities. Together these give the negative grid from the positive one.

Duhamel's formula bounds the norms of the first and second state derivatives in $M$ by 7 and 49. Hence the absolute second derivative of the mean is at most $4(2\cdot49+2\cdot7^2)=784$. On a cell of width $d$, the secant encloses the derivative to $784d/2$ plus twice the node error divided by $d$. Every derivative lies between $-8.4$ and $-6.5$. Linear interpolation costs at most $784d^2/8$ plus node error. The inverse retains both uncertainties. A comparison outside the domain is informative. The means at $M=4$ and 8 bracket the mean at $1/24$, so continuity alone gives an additional solution outside the calibration.

## Held outcomes

Use $2^{23}$ independent accepted simulated copies per panel. Each score is in $[-4,4]$. The simultaneous 99% Hoeffding error over eight means is $\sqrt{32\log(1600)/2^{23}}<0.00531$. The arrival at positive slope after 21 records gives a mean of $-0.336049$. Inverting its error interval gives the stated result. Bound each further prediction from the midpoint of the inferred interval by $4t$ times its full width using Duhamel's formula. All seven subsequent means agree within this and their counting error.

| Slope | Records | Preparation | Simulated mean |
| ---: | ---: | --- | ---: |
| −1/6 | 21 | Rest | +0.336054 |
| 0 | 21 | Rest | +0.001121 |
| 1/6 | 3 | Rest | −0.002432 |
| 1/6 | 12 | Rest | −0.150716 |
| 1/6 | 30 | Rest | −0.167527 |
| 1/6 | 21 | Sharp centre | +0.060029 |
| 1/6 | 21 | Starting address read | +0.072806 |

The simultaneous release remains a physical assumption. Keep the same swaps, voltage and exposure per bond, but execute the even bonds, then the odd bonds and then one electric step at every record. The predicted mean after 21 records becomes $-0.03538$. Reversing the two layers gives $-0.65389$. Both differ from the simultaneous reading beyond the detector error. The sign of a drift alone does not calibrate the release. This test measures the response of the selected charged line in its specified medium. [Empty-region work](EMPTY_ARM.md) and [spin and exchange](LINE_IDENTITY.md) constrain its interpretation. [Reproduction](README.md#reproduction)
