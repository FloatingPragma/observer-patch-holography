# Independent check of the bound-stock inertia

The unsorted labelled-stock calculation reproduces all 40 checked finite-ring energies within $4.1\times10^{-11}$ exchange units. Interval reconstruction from the archived X and Y counts gave one allowed winding at each exposure of all 60 Ramsey series on their declared initial branch. An analytic solution gives exact long-guide inertias **1, 34, 1,155, 39,236** for one through four symmetric stocks and **32** for the antisymmetric pair. [Independent program](independent_composite_check.py) · [Results](independent-composite-check.json) · [Compared experiment](COMPOSITES.md)

The [open-contact follow-up](NARROW_OPEN_RELEASE.md) tests whether those guide readings support an observer-calibrated release on two Level 13 circuits. An almost entirely low-bin source still leaves that range in flight. Independently timed echoes of the same circuit stations do not give a proper distance to the free excitation.

## Exact pair on the infinite uniform guide

Write $K$ for the dimensionless translation momentum. Fourier transforming the centre motion leaves amplitudes $v_r$ at positive separation $r$. Put $t=\cos(K/2)$ and $\delta=0$ for the symmetric pair or $1$ for the antisymmetric pair. The measured Hamiltonian gives

$$E v_r=34v_r-t(v_{r-1}+v_{r+1}),\quad r>1,\qquad E v_1=(17+\delta)v_1-tv_2.$$

For $v_r=z^{r-1}$ both equations hold at $z=t/(17-\delta)$, which has modulus smaller than one. The resulting band is $E(K)=17+\delta-\cos^2(K/2)/(17-\delta)$. The reciprocal zero-momentum curvature $1/E''(0)=2(17-\delta)$ distinguishes the symmetry sectors. These two numbers measure translation response in the specified generator and momentum units.

## All symmetric cluster sizes

Let $x_1<\cdots<x_n$ be the occupied ports of an infinite straight guide, $\cosh\rho=17$, and

$$ f_i=\frac{e^{iK}\sinh[(n-i)\rho]+\sinh(i\rho)}{\sinh(n\rho)},\qquad z_i=f_{i-1}/f_i.$$

The coordinate wave $\prod_i z_i^{x_i}$ has translation factor $e^{iK}$. At an interior separation its kinetic and diagonal terms give $E=17n-\sum_i(z_i+z_i^{-1})/2$. Each adjacent occupied pair removes two allowed moves and decreases the diagonal by 17. The recurrence $f_{i-1}+f_{i+1}=34f_i$ gives $z_i+z_{i+1}^{-1}=34$, cancelling precisely those terms. The same cancellation applies at each contact of a longer cluster. Every interior $|f_j|<1$, so the amplitude decays exponentially across each relative gap. At exceptional divisions by zero the relative-gap wave and dispersion follow by continuity. The resulting eigenvalue and inertia are

$$E_n(K)=\frac{\sinh\rho}{\sinh(n\rho)}[\cosh(n\rho)-\cos K],\qquad m_n=\frac{\sinh(n\rho)}{\sinh\rho}.$$

For each momentum there is precisely one contiguous relative configuration. Vectors vanishing on it have at least four occupied–vacant boundaries in every supported configuration. The contrast term alone gives energy at least 32 there, and the exchange term is positive. The displayed band has energy below 32 throughout. The min–max principle therefore selects it as the unique subthreshold line at that momentum. This identifies the lowest symmetric droplet for each finite $n$ in the infinite uniform guide.

The recursion is $m_1=1,\ m_2=34,\ m_{n+1}=34m_n-m_{n-1}$. The muon/electron ratio lies strictly between $m_2$ and $m_3$, and the tau/electron ratio between $m_3$ and $m_4$. Higher symmetric powers increase monotonically. This excludes a direct assignment of either measured ratio to **any** such lowest symmetric droplet, provided the one-stock inertia sets the electron scale and the coupling, homogeneous guide and mass dictionary are kept fixed. Mixed permutation sectors, other supports and dressed particles remain independent hypotheses. [PDG lepton benchmarks](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf)

## Finite-size, winding and clock checks

The second solver labels every stock and applies each literal seam transposition on the full position table. Translating around the periodic boundary simply increments each labelled port. A positive internal-permutation penalty selects the symmetric or antisymmetric sector. The selected eigenvector has zero penalty and satisfies the original physical operator to residual below $10^{-9}$. This checks the sign of a wrap through the boundary without using the ordering or signs of the first solver. The audit covers all five stock sectors on the ten-port ring and the one-stock and two pair sectors on the 18-port ring, at momenta 0, ±1 and ±2.

The nonlinear five-point inertias are computed again from the archived eigenvalues and fall within every stated sampling interval. On the 30-port quartet the exact infinite curvature gives 39,236, the noise-free finite-momentum estimate gives 39,236.98, and the Ramsey reconstruction gives 39,224.47 with simultaneous interval [38,755.84, 39,704.57]. Subtle finite-width bands need the long coherent exposures in this experiment. Separately, the audit intersects the intervals for **all** $2\pi$ windings allowed by each pair of quadratures. Their longest final gap-interval width is $9.55\times10^{-9}$. Integer exposures are blind to shifts of the initial energy difference by $2\pi$; the declared small-difference prior, checked from the spectrum, removes that alias. The counts are benchmark simulations on independently prepared coherent modes. [Quadratures, finite differences and uncertainties](composite-inertia.json)

From RER:

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.particles.standard_model.independent_composite_check --verify
~~~
