# Does the registered spatial clock select one doublet?

**The scalar clock by itself gives the same readings for both doublets and for no additional spin.** A nonconstant scalar *interaction* on the lowest positive band could distinguish them. After four ticks an illustrative, inversion-symmetric coupling transfers 8/9 of an initial bright signal into orthogonal slow modes. The registered scalar generator transfers zero.

[Executable check](spatial_modes.py) · [Clock predictions](spatial_modes.json) · [Registered spatial clock](../../../../../experiments/joined_seam/current_epoch.py) · [Internal comparison](../quark_identity/README.md) · [Signed address comparison](README.md)

## The actual low modes

Use the same internal comparison, for example owners 2 and 21, centre 5 and probe 7. The full internal algebra on the tested response has dimension 36. An operation commuting with it acts only on additional factors. Require that a spatial action preserve the calibrated clock and carry its twelve labelled port rays into one another. These are assumptions about the observer interface.

On the registered twelve-port cell let $A$ be adjacency and $J$ the antipodal permutation. The scalar Laplacian $5I-A$ has levels $0,5-\sqrt5,6,5+\sqrt5$ of dimensions 1, 3, 5 and 3. Write $\lambda=5-\sqrt5$ and $V$ for the lowest positive band. Its projector is

$$P=\tfrac14\left(I-J+(A-AJ)/\sqrt5\right).$$

The normalized bright records are $b_p=2P|p\rangle$. Each inner product is nonzero. Its value is 1 on the diagonal, −1 at the opposite port and $\pm1/\sqrt5$ otherwise. If a unitary carries these rays according to a proper chart turn, the preserved inner products force all twelve phases to agree. The rays span $V$. Hence the action on $V$ is the ordinary three-dimensional rotation up to one scalar phase. The two orders of perpendicular half turns agree, even allowing those phases. An independent spatial spin sign cannot be obtained by identifying the clock triplet itself with spin.

## The conditional selector

Attach one doublet $S$ to $V$, keeping the measured internal action unchanged. Consider only scalars under the simultaneous chart rotations, confined to this band. The dimension of the commuting algebra is

$$\frac1{120}\sum_g\big|\mathrm{Tr}(P R_g)\,\chi_S(g)\big|^2,$$

where $R_g$ permutes the ports. The script evaluates this sum in integer pairs for $1,\sqrt5$ using the [signed chart characters](certify.py).

| Added doublet | Scalar dimension | Allowed Hermitian operators |
|---|---:|---|
| Spatial $2$ | 2 | $aI+b\,L\cdot\sigma$ |
| Weak $2'$ | 1 | $aI$ |

Here $(L_i)_{jk}=-i\epsilon_{ijk}$ on the real spatial axes and $\sigma$ are the matching Pauli analyzers. Both are axial, so the contraction respects inversion. It has eigenvalues −2 and 1 with multiplicities 2 and 4. Together with identity it exhausts the two-dimensional case. For repeated copies of $2'$ any scalar can still act on the copies but leaves the slow direction unchanged. Thus **a measured change of slow direction under this class of interactions** would distinguish the spatial doublet among these two options. The registered clock on $V$ is $\lambda I/2$. Its coefficient $b$ is zero and it leaves both choices possible.

## Four local ticks

Use port zero of the local clock. One tick corresponds to a quarter period of the registered uniform and bright comparison, $\pi/\lambda$ in its exposure units. Keep that calibration fixed. For the controls only, add $bL\cdot\sigma$ on $V$ and leave the uniform component alone. After four ticks the amplitude returning to the starting bright direction is $(2e^{-ix}+e^{2ix})/3$ with $x=4\pi b/\lambda$, for either spin input. Measure its squared norm on a pure bright input. Separately measure port zero with the clock's balanced uniform and bright inputs in the two quadratures.

| Added coefficient | Orthogonal slow probability | Cosine port | Sine port |
|---|---:|---:|---:|
| 0 | 0 | 0.311004 | 0.166667 |
| $+\lambda/12$ | 8/9 | 0.079612 | 0.097222 |
| $-\lambda/12$ | 8/9 | 0.079612 | 0.013889 |

These are finite predictions. The added couplings are sensitivity controls. The native comparison gives no evidence here that a quark source activates one. A response from higher bands, anisotropic forcing or a change of the internal measurement lies outside the selector. Neither the existence of an additional factor nor a universal exchange sign follows from the clock.

From the RER root run

~~~sh
OPENBLAS_NUM_THREADS=1 python -B -W error -m model.candidate_laws.reciprocal_seam.particles.standard_model.quark_spin.spatial_modes
~~~
