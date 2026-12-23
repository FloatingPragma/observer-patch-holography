# Can an exact change of the return rule give one speed?

[Hinge Pairs](README.md) · [Distant measurements](REMOTE.md) · [Ratio checks](test_remote.py)

**On the extended regular chart the squared principal phases give different spatial slopes, even at the lower edge.** A common change of length or time units leaves the ratio unchanged. Below is a constraint on any proposed repair of this discrepancy. It concerns a specific reading of a field. The final law remains open.

## 2a and 2b · The measured coefficients

The [stations](REMOTE.md) determine $a,b$ for each channel in the stated two-band family. Write $s=2(\cos k_1+\cos k_2+\cos(k_1-k_2))$ and $x=3-\sqrt{6-s}$. Here $x$ is the [signed spatial response](BALANCE.md). At $k=(2\pi/3,-2\pi/3)$ it vanishes. For a displacement $(q,0)$ from that point, $s=-3+q^2+O(q^3)$, so $x=q^2/6+O(q^3)$. This continuation of a local operator supplies a chart for comparing slopes. No station measures a wavelength beyond the disk.

On the lower spatial branch the cosine per pair of deliveries is $C(x)=a+3b-bx$. For the sum $C(0)=1$. For the differences put $\phi_0=\arccos C(0)$. The slope of $\arccos^2 C(x)$ at zero is $2b$ on the sum and $2b\phi_0/\sin\phi_0$ on the differences, by differentiation and a limit at one. Thus with subscripts for the two channels the observable test of one coefficient is

$$
\frac{\text{squared phase slope of differences}}{\text{squared phase slope of sum}}
=\frac{b_d}{b_s}\frac{\phi_0}{\sin\phi_0}.
$$

| Loaded group | $b_s=b_d$ | $\cos\phi_0$ | Ratio |
|---|---:|---:|---:|
| Hinge Pairs, both switches | $2/49$ | $43/49$ | 1.04293 |
| Hinge Corners, control | $2/25$ | $19/25$ | 1.08856 |

The ratios test the coefficient of **squared** phase against squared wave number near the edge. They are neither ratios of front speeds nor measurements of acceleration. A common affine clock or common smooth spatial reparametrization with a nonsingular linear part multiplies both leading coefficients in corresponding directions by the same factor. The discrepancy survives. With the centered difference $(1-C)/2$ the ratio is one and the [gap in spatial units](BALANCE.md) remains fixed. No frequency convention is selected by this comparison alone.

For a finite error check suppose each of the two training ratios at a station is known within $10^{-5}$ after normalization. Keep the two-band family, the carrier, local alignment and real phases. For either training distance $|\delta a|\le10^{-5}/6$. Since $|a|\le1$, the [inversions](REMOTE.md) bound $|\delta b^2|$ by $9\cdot10^{-5}/40$ or $13\cdot10^{-5}/48$ respectively. These give $|\delta b|<0.002b$ at the tabulated values and $|\delta C(0)|<0.001$.

For $0\le t<\pi$ put $h(t)=t/\sin t$, with $h(0)=1$. Then $h(t)\ge1+(1-\cos t)/3$ since the derivative of $t-\sin t\,(4-\cos t)/3$ is $2(1-\cos t)^2/3$. For $t<\pi/2$ we also have $h(t)\le1/\cos t$ by $\tan t\ge t$. Even allowing the sum a small positive edge, the [rational bound](test_remote.py) on the ratio is therefore

$$
\frac{0.998}{1.002}\,0.999\left(1+\frac{1-43/49-0.001}{3}\right)>1.03 .
$$

This margin is on the ratios. A bound on raw detector noise would also have to account for the small first signal at each distance and the gain calibration.

## A constraint before adding more memory

**Claim.** On a fixed chart take two branches with cosines per common sampling interval

$$
C_s(q)=1-uq^2+o(q^2),\qquad C_d(q)=c-vq^2+o(q^2)
$$

where $u,v>0$ and $-1<c<1$. If $u,v,c$ are algebraic numbers, the squared principal phases cannot have the same leading spatial coefficient.

**Proof.** Equality requires $u=v\phi/\sin\phi$ with $\phi=\arccos c$. This would make $\phi=(u/v)\sqrt{1-c^2}$ nonzero and algebraic. But $e^{i\phi}=c+i\sqrt{1-c^2}$ is algebraic, contradicting [Lindemann's theorem](https://encyclopediaofmath.org/wiki/Lindemann_theorem) for the nonzero algebraic number $i\phi$.

**Which local rules are covered?** For example, take a fixed finite set of linear registers, finite spatial and temporal range and a repeating finite cell, with algebraic coefficients. Examine an extended periodic chart in an integer lattice direction about a carrier whose translation factors are algebraic. Require a nonzero polynomial dispersion constraint there and the two expansions above. A finite linear recurrence gives such a constraint when its characteristic determinant is nontrivial along that direction. Pairing a temporal factor with its reciprocal and clearing denominators gives a polynomial in their half sum, the cosine.

To check the algebraicity, expand that polynomial in $q$. Its coefficients are polynomials in the cosine with algebraic coefficients, since translations give finite sums of exponentials with integer frequencies and algebraic multipliers. Divide out any common power of $q$. The first nonzero coefficient vanishes at the limiting cosine, so that cosine is algebraic. Substitute the limiting value plus $q^2 t$ for the cosine. This substitution cannot make a nonzero polynomial identically zero for $q\ne0$. Its first nonzero coefficient is a polynomial in $t$ with algebraic coefficients. The bounded branch $t(q)$ tends to minus its spatial coefficient, so that limit is a root. This argument also allows coincident roots at the carrier.

This excludes an **exact** repair by adjusting rational weights or adding finitely many algebraic linear returns in this class. For example, with equal slopes in the centered difference, adding more opposite pairs uniformly reduces the phase discrepancy as $\phi_0$ decreases, but does not reduce the squared spatial gap of 3. There is no uniform lower bound on the discrepancy from algebraicity alone. A finite tolerance, a limit in which the gap in sampling units vanishes, a different observable or a nonperiodic or interacting response requires its own test. No OPH axiom imposes the exact squared principal phase criterion.
