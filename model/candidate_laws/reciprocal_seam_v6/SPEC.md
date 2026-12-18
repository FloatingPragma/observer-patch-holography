# Specification of the reciprocal seam v6 candidate law

[Overview](README.md) · [Registration](candidate.py) · [Geometry](geometry.py) · [Scorecard](SCORECARD.md) · [Research](research/README.md) · [OpenWave](openwave/README.md)

The reciprocal seam v6 candidate keeps the fixed echosahedral carrier of [reciprocal seam v5](../reciprocal_seam_v5/SPEC.md): oriented twelve-port, thirty-seam icosahedral cells on the complete trivalent spheres of `20·4^L` cells, the five-mode exterior code on $\mathbb{C}^3 \oplus \mathbb{C}^2$, the booked port generators $H_p = P_p - Q_p$, and per-observer normal-translation decoding from surface records. It replaces the static halting pass, scalar tree-only release, and symmetric simultaneous gateway step with a coherent quantum repair Hamiltonian on closed dual faces.

## Instruments

Each native observer occupies one oriented twelve-port icosahedral cell on the [fixed sphere](../../executable_model/README.md) with thirty internal seams and three exterior gateways `(0, 1, 2)` ordered positively around the outward normal of the sphere. Every exterior contact participates in coherent repair without quenched `1/16` seam punctures; the `15/16` enrollment mask of `v5` is retained as a falsifying control.

The cell carrier is the five-mode CAR exterior algebra $\Lambda^\bullet(\mathbb{C}^3 \oplus \mathbb{C}^2)$ tensored with a two-component local tangent spinor $\psi_x \in \mathbb{C}^2$. Electric charge is carried by the traceless generator $Q = T_3 + Y$ on $\mathbb{C}^3 \oplus \mathbb{C}^2$, where $Y = \operatorname{diag}(-1/3,-1/3,-1/3,1/2,1/2)$ and $T_3 = \operatorname{diag}(0,0,0,1/2,-1/2)$, giving $\sin^2\theta_W = \operatorname{Tr}(T_3^2)/\operatorname{Tr}(Q^2) = 3/8$.

## Cell

The booked one-stock cell hand is $L/2$, where $L$ is the graph Laplacian of the twelve-port, thirty-seam icosahedron. Its eigenvalues are $0$ ($\times 1$), $5 - \sqrt{5}$ ($\times 3$, the `G/4` tilt band), $6$ ($\times 5$), and $5 + \sqrt{5}$ ($\times 3$). All sixty proper rotations of the icosahedron preserve this generator. The twelve port service generators $H_p = P_p - Q_p$ of [charts.py](../reciprocal_seam_v5/charts.py) satisfy the commutant closure theorem and generate $\mathfrak{su}(3) \oplus \mathfrak{su}(2) \oplus \mathfrak{u}(1)$ on the five-level single-stock sector.

## Primary

On the forty-nine ordered load-pair inputs `(0, 1, 2)` with multiplicities `[1, 5, 1]`, the single-contact primary seam write preserves total load, attains the pair load minimum, keeps fair `1/2` placement on all twenty odd-total inputs, and forms complete Kraus families across all 300 directed seam and contrast checks, inherited directly from [dynamics.py](../reciprocal_seam_v5/dynamics.py).

## Spinor transport

Let $X_f \in S^2$ be the unit-sphere embedding of the $10\cdot 4^L + 2$ dual corners from the $\ell = 1$ harmonic triplet of the dual corner Laplacian, and let $C_x \in S^2$ be the spherical circumcenter of the three corners bounding cell $x$. The geodesics connecting adjacent circumcenters $C_x, C_y$ are orthogonal to the shared triangle edge of length $\ell_{xy}$, giving an exact Voronoi dual with cell spherical area $A_x$ and geodesic arc $d_{xy}$.

At each cell $x$, a smooth single-valued frame lift $S_x \in \mathrm{SU}(2)$ on $S^2 \setminus \{\text{south pole}\}$ fixes an orthonormal right-handed tangent basis $(e_{1,x}, e_{2,x}, C_x)$. Geodesic parallel transport $U_{\mathrm{geo}}(x \leftarrow y) \in \mathrm{SU}(2)$ defines the strictly diagonal seam spin connection

$$\Omega_{xy} = S_x^\dagger U_{\mathrm{geo}}(x \leftarrow y) S_y \in \mathrm{Spin}(2).$$

Because $S_x$ cancels at every vertex around any closed loop, the spinor holonomy around every five-cell pentagon and six-cell hexagon equals $\exp(\mp i A_f/2\,\sigma_3)$ with zero spurious $\mathbb{Z}_2$ defects, and the sum of face holonomies matches Gauss–Bonnet ($4\pi$) to machine precision.

The curved-sphere Wilson–Dirac repair Hamiltonian on the area-symmetrized spinor field $\tilde\psi_x = \sqrt{A_x}\,\psi_x$ is

$$H_D(m) = \sum_{(x,y)} \left[ -\frac{i\,\ell_{xy}}{2\sqrt{A_x A_y}}\, \tilde\psi_x^\dagger (\sigma \cdot \hat t_{xy}) \Omega_{xy} U_{xy} \tilde\psi_y + \text{h.c.} \right] + \sum_{(x,y)} \frac{r\,\bar a\,\ell_{xy}}{2 d_{xy}}\, \left\|\frac{\tilde\psi_x}{\sqrt{A_x}} - \Omega_{xy} U_{xy}\frac{\tilde\psi_y}{\sqrt{A_y}}\right\|^2_{\sigma_3} + m \sum_x \tilde\psi_x^\dagger \sigma_3 \tilde\psi_x,$$

where $\hat t_{xy}$ is the unit tangent from $C_x$ to $C_y$, $\bar a$ is the mean geodesic arc, $r = 1$ is the dimensionless Wilson disagreement coefficient, and $U_{xy}$ is the gauge link transport. Parity-paired four-component Dirac spinors use $H_4(M) = \tau_3 \otimes H_D(0) + M (\tau_1 \otimes I_2)$, which satisfies $H_4(M)^2 = I_2 \otimes (H_D(0)^2 + M^2 I)$ with zero $O(a m)$ Wilson mass shift.

## Cyclic plaquettes

Coherent seam evolution acts on the closed cyclic cell graph containing all $10\cdot 4^L + 2$ five- and six-cell dual faces $f$, removing the acyclic-tree restriction of `v5`. Each exterior seam $s = (x, y)$ carries an oriented electric flux $E_s$ satisfying local charge balance $\sum_{s \text{ out of } x} E_s - \sum_{s \text{ into } x} E_s = q_x$, and each dual face $f$ carries the plaquette holonomy $\Phi_f = \sum_{s \in \partial f} \theta_s$. The gauge repair Hamiltonian is

$$H_{\mathrm{gauge}} = \frac{\kappa_E}{2}\sum_s E_s^2 - \beta \sum_f \cos\Phi_f.$$

Two candidate electrodynamic branches are tracked side by side in the research program:
- **Branch 1 (screen gauge rotors):** Compact `U(1)` and non-Abelian `SU(3)` seam links with dual-face plaquettes $-\beta \cos\Phi_f$ operating in a weak-coupling window on the closed sphere.
- **Branch 2 (boundary-current bulk gauge field):** Global `U(1)` charge balance on interacting screen matter whose conserved bilinear current $J_\mu = :\!\bar\psi \gamma_\mu \psi\!:$ decodes directly into an unconfined 3+1D Maxwell field via normal translation, reserving screen gauge confinement for `SU(3)` color.

## Load evening

The repulsive quadratic load-evening penalty of `v5` on each cell occupancy,

$$H_{\mathrm{load}} = \mu_0 \sum_x (\hat n_x - \bar n)^2, \qquad \mu_0 > 0,$$

satisfies an exact Fierz exchange identity on half-filled parity-paired fermions: the Hartree term vanishes at neutrality while the Fock exchange channel produces an attractive chiral condensate interaction $-\frac{\mu_0}{2}\sum_x [(\bar\Psi_x \Psi_x)^2 + (\bar\Psi_x i\gamma_5 \Psi_x)^2]$. Above the universal critical coupling $\kappa_c = g_c/\bar a \approx 1.07$, self-consistent pairing dynamically generates a composite mass $M \ll \Lambda_{\mathrm{UV}}$ without inserting any bare fermion rest mass.

## Gateway schedule

To avoid the two-eigenvalue ceiling of real-symmetric $C_3$-invariant updates (`prop:cyclic`), each cell updates its three exterior gateways `(0, 1, 2)` in fixed positive cyclic order with identical step $\tau$:

$$U_{\mathrm{cyc}}(\tau) = e^{-i\tau H_2} e^{-i\tau H_1} e^{-i\tau H_0}.$$

Its effective Floquet generator $H_{\mathrm{eff}}(\tau) = (i/\tau)\log U_{\mathrm{cyc}}(\tau)$ acquires an $O(\tau)$ purely imaginary antisymmetric commutator term $-\frac{i\tau}{2}([H_1,H_0] + [H_2,H_1] + [H_2,H_0])$, breaking time reversal and splitting the degenerate $C_3$ doublet of the `G/4` tilt band into three distinct rates with a nonzero Jarlskog invariant.

## Holographic decoding

There is no observer-independent spacetime and no objective global quantum field theory on a fixed background. Each observer reconstructs its own effective 3+1D de Sitter interior and bulk particle content from finite-patch surface correlations without applying `v5`'s $e^{-i L H^3}$ Gaussianizer; separate observers' descriptions agree strictly across their overlapping comparable records. Normal depth $z$ is conjugate to the timelike excess $q = \sqrt{\omega^2 - k^2}$:
- Conserved bilinear currents $J_0 = :\!\psi^\dagger \psi\!:$ (`Δ = 2`) decode into the $z = 0$ normal electric field $E_z|_{z=0}$ of a 3+1D massless Maxwell photon with spectral weight proportional to $k^2/q$ and static susceptibility $\chi_{J_0}(k) = k/16$.
- Composite fermion-scalar channels $\mathcal{O}_\Psi = :\!\phi\psi\!:$ (`Δ = 3/2`) decode into 3+1D Dirac fermions whose cumulative spectral weight grows linearly in $k_z = \sqrt{q^2 - M^2}$ above the relativistic mass threshold $\omega = \sqrt{k_j^2 + M^2}$.
- Omitting the cubic Gaussianizer preserves $O(1)$ connected three-point couplings $\langle \mathcal{O}_\Psi J_0 \mathcal{O}_\Psi^\dagger \rangle_c$ on finite patches.

## What is declared

Every setting is registered in [candidate.py](candidate.py) under `PARAMETERS`, and every design choice with its matched alternatives is logged in the OpenWave choice ledger [openwave/DESIGN.md](openwave/DESIGN.md). Declared inputs are dimensionless cell/seam couplings ($r$, $\mu_0$, $\kappa_E$, $\beta$, $\tau$), the trivalent echosahedral carrier, the five-mode exterior code, and the local decoding rule. No particle rest mass, mass ratio, mixing angle, background spacetime metric, or gauge group label is placed in `PARAMETERS`.
