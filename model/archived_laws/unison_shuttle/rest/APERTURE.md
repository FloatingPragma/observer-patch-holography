# What a single flux contrast can imply

**2a · One observer.** Receiver 0 can form a signed contrast from the
[delivered opening meters](CURRENT.md). Let $i=(h,t)$ label a home
and an active cut. Use weights $w_i$ on the original home fluxes,
pulling back any whitening transformation. Suppose the noiseless
calibrated means are $f_i+b_h$, with arbitrary fixed offsets at the
homes. If $\sum_t w_{ht}=0$ at each home, the offsets cancel exactly.
Use a lower confidence limit $L>0$ on this contrast of means,
including the meter covariance. On the coverage event,

$$
L^2\le\left(\sum_i w_i f_i\right)^2\le B\sum_i f_i^2,
\qquad B=\sum_i w_i^2>0.
$$

An assumed flux unit multiplies $L$ by that unit when the weights are
held fixed. Unknown time-dependent offsets can invalidate the premise.

## 2b · Conditional prediction for light

Identify $f_i$ with electric flux through a physical aperture of
area $0<a_i\le A$ in a specified local frame. Use units in which
electric energy density is $|\mathbf E|^2/2$. Surface Cauchy–Schwarz
bounds the area integral $E_i$ of electromagnetic energy density
below by $f_i^2/(2a_i)$. In three space dimensions this integral has
units of energy per length. A volume energy would also require a depth
and control of the field across it.

At each aperture use the [six opposite null directions](../fringe/BOUND.md#2b--conditional-prediction-for-six-beams)
with the same frame and affine normalization. Let $F_i$ be the area
integral of their average $-d\theta/d\lambda$ for twist-free beams.
With traceless Maxwell stress, nonnegative remaining null contributions
and null balance at common coupling $\kappa>0$, the mixed terms cancel
and $F_i\ge(4\kappa/3)E_i$. Hence

$$
\sum_i E_i\ge\frac{L^2}{2AB},\qquad
\sum_i F_i\ge\frac{4\kappa}{3}\frac{L^2}{2AB}.
$$

These sums count the sampled aperture and cut pairs, including any
overlap. They do not give an instantaneous total, a time integral or
focusing along one distant ray. The active labels do not synchronize
the homes. [Aperture.lean](Aperture.lean) checks the offset, flux and
summation steps. Flux calibration, physical area, Maxwell stress and
optical response remain separate premises.

## What would a common expansion rate require?

Under the same null balance, the source inequality also holds directly
for area integrals $R_{ht}$ of the six-direction mean of $\mathrm{Ric}(k,k)$.
Optical loss alone cannot imply this bound, since shear and expansion
squared also contribute. Suppose each of $N$ cuts is simultaneous at
80 homes in a spatially flat homogeneous isotropic description, with
$0\le R_{ht}=2a_{ht}d_t$ and $d_t=-dH/d\tau$ in comoving proper time.
For detector limit $L$, flux unit $e>0$ and $F=L^2/(BN)$,
[Expansion.lean](Expansion.lean) gives

$$
\frac{2\kappa e^2}{3A}NF\le\sum_{h,t}R_{ht}\le160A\sum_t d_t,
\qquad \frac1N\sum_t d_t\ge\frac{\kappa e^2 F}{240A^2}.
$$

This excludes constant $H$ under these hypotheses. The average counts
each cut once. Proper-time integrals need independent timing, and
the signs of $H$ and acceleration remain open.
