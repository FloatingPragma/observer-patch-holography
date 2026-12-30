# What the static ring measures about a positive mass spectrum

The [ordinary complete sphere](ordinary/README.md) now gives the same zero added term for the mean static channel without an installed ring. On Level 202 its physical collectors still force exponentially declining normalized response.

Two exterior receivers [predict the signed circulation](mixed_response/README.md), including opposite signs when one collector moves. A [charged-probe test](charged_probe/README.md) on this mounting distinguishes the direction of a paid pulse from the sign of the released stock.

The same ring now has a [four-release signed circulation with equal work on every bond](one_grant/solenoidal/README.md), [matched paths around one loop](ward/README.md), and [three adjacent clocked outlets](one_grant/three_clocks/interior/README.md). A separately funded buyer detects the circulation contrast. Dating the catches breaks the single scalar equation that holds at clearance. With a [vacancy closing one arm](one_grant/bridge_amplitude/README.md), the earliest counts also test a common scalar amplitude with direct intensity detection.

A [remote, twice-weighted source comparison](remote_probe/README.md) rejects a positive massive contribution to the original channel even with a prompt local response. Changing the measured boundary loss gives a positive control with effective squared-mass shift 1/3.

**Two distinct spatial readings suffice.** On the six-station ring the measured scalar gain obeys $xG(x)=1$ at each measured spatial eigenvalue $x$. If one common, nonnegative mass-squared measure describes this channel through $G(x)=\int_0^\infty (x+t)^{-1}\rho(dt)$, the measurements force **all its coupled weight to $t=0$**. The unit amplitude in the observed normalization fixes $\rho=\delta_0$. The result holds separately on the near and far mountings and on both Levels 1 and 202. [Exact extraction and controls](read.py) · [Bilateral static experiment](../README.md)

| Measured loss per exterior branch | Eigenvalues $x$ | Measured gains $G(x)$ |
| --- | --- | --- |
| Near, $1$ | $1,2,4,5$ | $1,1/2,1/4,1/5$ |
| Far, $2/3$ | $2/3,5/3,11/3,14/3$ | $3/2,3/5,3/11,3/14$ |

For each source separately, count actual transfers on each interior bond. The share of outward payments that never return from the attached branch sets its loss. These measurements determine the ring operator $A=L+\operatorname{diag}(\ell)$ independently of inverting the response. The six observed source columns of $G$ are the mean payments per door per launch at each station. Applying $A$ and $G$ to the same cosine contrast of those columns gives each pair in the table. Shifted cosines also check the degenerate modes. These are signed sums of separate source exposures. On the held mounting with one promoted catcher, the reader verifies $AG=I$ directly. Its positive losses and nonzero off-diagonal bonds again give at least two distinct positive eigenvalues. [Level 202 books](../books.json.gz) · [Complete Level 1 books](../small.json.gz)

Three of the spatial modes have also been measured directly by [one paid receiver using equally funded source pairs](paid_modes/README.md). Both signs of the contrast and a rotated preparation were run on the same mounting. A [single-grant experiment](one_grant/README.md) tests the time dependence and mirror symmetry using exactly one moving science unit in every timed trial.

### Exact support and a finite-resolution test

For $0<x<y$ with $0<G(x)<\infty$, normalize the contribution to the reading at $x$ as $\nu_x(dt)=\rho(dt)/((x+t)G(x))$. Then

$$
D=\frac{yG(y)}{xG(x)}-1
=\frac{y-x}{x}\int\frac{t}{y+t}\,\nu_x(dt).
$$

The integrand is strictly positive at every $t>0$. Equal products give $D=0$, hence zero positive-$t$ weight. If an experiment only bounds $D$ from above, monotonicity of the integrand gives, for any threshold $s>0$,

$$
\nu_x([s,\infty))\leq \min\!\left(1,\frac{Dx(y+s)}{(y-x)s}\right).
$$

For example, if the products at $x=1$ and $y=5$ were each known only to lie between $0.99$ and $1.01$, at most $7/396$ of the **response at $x=1$** could come from $t\geq2$. The archived cycle averages are exact. A common two-pole control with weights $3/4$ at each of $t=0$ and $t=2$ matches $G(1)=1$ but gives $5G(5)=9/7$. Its positive-$t$ fraction at $x=1$ is $1/4$, saturating the bound. [Control calculation](read.py)

### What identifies a physical mass?

The observer records establish the static gains, the loss and their common spatial operator. To interpret $t$ as relativistic mass squared requires identifying this reading as the zero-temporal-frequency response of the same physical channel, with calibrated spatial momentum, a common nonnegative spectral weight, and the stated resolvent including the separately measured boundary loss. Mode-dependent residues or additional contact terms can change the inference. For example, a purely massive $t=2$ mode with residue $(x+2)/x$ chosen separately at each setting fits the entire table. Any completely uncoupled massive sectors are invisible to this measurement.

A further distinction survives even when the static support theorem holds. Diffusion with transfer $1/(x+p)$ and a damped wave with transfer $1/(x+p+p^2)$ agree at $p=0$ for every measured mode. At $x=1,p=1$ they predict $1/2$ and $1/3$ under a shared time calibration. The ring's observers have already timed individual excursions with a separate paid clock. A [prepaid motor at the absorbing outlet](timed_modes/README.md) dates the same three spatial contrasts. Their buildup excludes homogeneous diffusion with a common elapsed interval, while dose doubling shows the early service response saturates. Connecting this scalar channel to a transverse electromagnetic excitation would then address photon identity. [Measured return-dependent modes](../return_spectrum/README.md) · [Independent clock and free race](../return_spectrum/independent_clock/README.md)

If the same physical channel also creates massive charged pairs, its positive pair weight would force a strictly different ratio of static gains. The [joint photon and charged-pair comparison](PAIR.md) spells out the normalization and the observer reading that would distinguish it.

Run `python3 -IBS read.py` to repeat the exact comparisons from the original books.
