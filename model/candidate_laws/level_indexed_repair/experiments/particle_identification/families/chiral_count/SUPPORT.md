# Testing whether the observed charges fit inside one electric unit

The three-arm experiment’s three catchers acquired one paid deposit apiece, with calibrated residues **(−1, 0, +1) modulo three**. The alternative integer assignments **(+2, −3, +1)** give the same residues and the same zero sum. Replaying all 3,744 local science entries verifies that every funded, incoming and outgoing contribution to the native modular comparison is unchanged. The work prices and source-mark reports are unchanged as well. These are integer lifts of the measured catcher responses. Establishing a conserved real electric charge or identifying three species would take additional measurements. [Three-arm books and calibrations](../../../../openwave/charge/three_arm/README.md) · [Exact replay](support.py)

### One calibrated flux setting

Enroll the same travelling object in four coherent alternatives with relative electric exposures $0,\theta,2\theta,3\theta$. Its integer charge $q$ is in a unit independently fixed by a signed electrical standard. With $z=e^{iq\theta}$ and $\cos\theta=3/5$, use input and analysis port weights $(5,11,11,5)/32$ and the indicated relative signs. A monitored output has amplitude

$$U_q=(-5+11z-11z^2+5z^3)/32=(z-1)(5z^2-6z+5)/32.$$

Writing $c_q=\cos(q\theta)$ gives $p(q)=|U_q|^2=(1-c_q)(5c_q-3)^2/128$. Its exact zeros among integers are **0 and ±1**. Indeed $5^n\cos(n\theta)$ starts with 1,3 and obeys $a_{n+2}=6a_{n+1}-25a_n$. For $n>0$ it is 3 modulo 5, so $e^{i\theta}$ has infinite order. A charge-preserving detector averages these nonnegative probabilities on an unresolved mixture; an exact zero certifies the support of the entire enrolled population.

For the three equal-exposure alternatives above, the ordinary assignments give zero. The exotic assignments predict **121/625, 69696/78125, 0**, respectively, for a pooled fraction **84821/234375**. One can also test each catcher’s preparation separately. A finite null has no uniform reach over unbounded integers at this setting: $p(61)$ is already below $5\times10^{-6}$ and integer rotations recur arbitrarily close to 1. On an independently bounded roster, divide a dark-probability upper bound by the smallest exotic $p(q)$ on that roster to bound its total exotic fraction.

### A finite-resolution bound without a maximum charge

Draw the flux angle independently and uniformly on $[0,2\pi)$ for each trial. For this different analyzer use

$$U_q(\theta)=(z-1)(z^2-2\cos\theta\,z+1)/8.$$

Its four path weights can be realized with fixed splitting and combining powers $(1,3,3,1)/8$: the two middle paths have signed transmission factor $(1+2\cos\theta)/3$ in addition to the polynomial’s signs. Include all redirected power and misses in the original trial denominator. The dark probability is $(1-c_q)(c_q-\cos\theta)^2/8$. Orthogonality of the integer harmonics gives its exact uniform average:

| Absolute charge | 0 or 1 | 2 | 3 or greater |
|---|---:|---:|---:|
| Dark probability | 0 | 3/32 | 1/8 |

For $|q|\ge2$, the mean of $(c_q-\cos\theta)^2$ is 1. In the term multiplied by $c_q$, only the overlap with $\cos^2\theta$ survives, with mean $1/4$ at $|q|=2$ and zero above. Consequently a measured dark fraction $d$ implies **$8d\le f_{|q|>1}\le32d/3$** on the ideal inclusive sample. The upper bound uses a one-sided upper confidence limit on $d$ in a finite experiment. If every exotic sector has detection efficiency at least $\eta>0$ and the absolute probability calibration error is at most $\epsilon$, the conservative upper bound is $32(d_{\rm upper}+\epsilon)/(3\eta)$. The held equal-exposure exotic example gives **7/96**. With a prior integer bound $|q|\le B$, an equally spaced grid of $M>3B$ fluxes gives the same averages for $B\ge1$ because the integrand has Fourier degree at most $3B$. Without such a bound, $q=M$ and $M+1$ are exactly dark on the grid. Continuous uniform flux here means a calibrated sampling distribution seen by the traveller.

**What must be calibrated.** Use the same charge sector, preparation and clock conditions on all four alternatives. Verify their coherence, relative phases, splitter weights, path transmissions and flux orientation with independent standards. Check zero flux, a known neutral and the two unit charges; an independently measured nonunit charge or an injected bright-port phase is a sensitivity control. Incoherent paths can produce false dark-port counts; blocked paths, charge-dependent losses, or an inactive flux coupling can hide an exotic sector. Give each claimed species nonzero coverage, including a quantitative lower response bound for a finite exclusion. The instrument is even in $q$, so resolving signs requires a separate comparison. Its predicted fringe has yet to be measured for the native three catches. [Physical phase and sign premises](../../charge/flux_phase/README.md)

Run `python3 -IBS support.py` in this directory.
