# Specification of the reciprocal seam v6 candidate law

[Overview](README.md) · [Registration](candidate.py) · [Dynamics](dynamics.py) · [Geometry](geometry.py) · [Scorecard](SCORECARD.md) · [Research](research/README.md) · [OpenWave](openwave/README.md)

The reciprocal seam v6 candidate runs on the fixed echosahedral federation of `20·4^L` oriented twelve-port icosahedral cells (`L = 202` for the self-reference cosmological hypothesis). One unified five-mode CAR exterior carrier paired with a local tangent spinor governs both phases of the law: a halting, schedule-confluent settling pass across all three exterior contacts per cell, followed by one static, symmetric, Hermitian repair Hamiltonian on the settled screen with frozen dimensionless couplings (`r = 1`, `μ_0 = 1.25`, `g_0 = 1`, `λ_cyc = 1`) and unfiltered per-observer 3+1D normal-translation decoding.

## Instruments

Each native observer occupies one oriented twelve-port icosahedral cell on the [fixed sphere](../../executable_model/README.md) with thirty internal seams and three exterior gateways `(0, 1, 2)` ordered positively around the outward normal of the sphere. Every exterior contact participates in settling and coherent transport without quenched `1/16` seam punctures; the `15/16` enrollment mask of `v5` is retained strictly as a falsifying control.

The cell carrier is one fermionic register:

$$\mathcal{H}_x = \Lambda^\bullet(\mathbb{C}^3_{\mathrm{color}} \oplus \mathbb{C}^2_{\mathrm{weak}}) \otimes \mathbb{C}^2_{\mathrm{spin}} \otimes \mathcal{H}_{\mathrm{port}},$$

where the five-mode CAR exterior algebra $\Lambda^\bullet(\mathbb{C}^3 \oplus \mathbb{C}^2)$ has dimension `32`. Electric charge is carried by the traceless generator $Q = T_3 + Y$ on $\mathbb{C}^3 \oplus \mathbb{C}^2$, where $Y = \operatorname{diag}(-1/3, -1/3, -1/3, 1/2, 1/2)$ and $T_3 = \operatorname{diag}(0, 0, 0, 1/2, -1/2)$, fixing $\sin^2\theta_W = \operatorname{Tr}(T_3^2)/\operatorname{Tr}(Q^2) = 3/8$. The seven-stock primary register `[1, 5, 1]` embeds isometrically as the invariant subspace

$$\mathcal{H}_7 = \Lambda^0(\mathbb{C}^5) \oplus \Lambda^1(\mathbb{C}^5) \oplus \Lambda^2(\mathbb{C}^2_{\mathrm{weak}}) \subset \Lambda^\bullet(\mathbb{C}^3 \oplus \mathbb{C}^2),$$

corresponding to exterior bit masks `(0, 1, 2, 4, 8, 16, 24)` with loads `(0, 1, 1, 1, 1, 1, 2)` and charges `(0, +1/3, +1/3, +1/3, 0, -1, -1)`.

## Cell

The booked one-stock cell hand is $L/2$, where $L$ is the graph Laplacian of the twelve-port, thirty-seam icosahedron. Its eigenvalues are $0$ ($\times 1$), $5 - \sqrt{5}$ ($\times 3$, the `G/4` tilt band), $6$ ($\times 5$), and $5 + \sqrt{5}$ ($\times 3$). All sixty proper rotations of the icosahedron preserve this generator. The twelve port service generators $H_p = P_p - Q_p$ of [charts.py](../reciprocal_seam_v5/charts.py) satisfy the commutant closure theorem and force $\mathfrak{su}(3) \oplus \mathfrak{su}(2) \oplus \mathfrak{u}(1)$ on the five-level single-stock sector, with exact $\mathbb{Z}_6$ descent across all `32` states of $\Lambda^\bullet(\mathbb{C}^3 \oplus \mathbb{C}^2)$ to $G_{\mathrm{SM}} = (\mathrm{SU}(3)_c \times \mathrm{SU}(2)_L \times \mathrm{U}(1)_Y)/\mathbb{Z}_6$.

## Settling and record writing

From a uniformly random initial assignment on the complete three-contact sphere (either on $\mathcal{H}_7$ or on the full `32`-state exterior algebra), each exterior contact executes one unified fair CAR load-evening Kraus operation implemented in [dynamics.py](dynamics.py):

- **Equal loads ($n_x = n_y$):** hold without transfer.
- **Odd load difference ($|n_x - n_y| = 1$):** fair stay or swap with amplitude $1/\sqrt{2}$ each and collar bit $c \in \{0, 1\}$.
- **Strict unevenness ($|n_x - n_y| \ge 2$):** one-mode CAR fermionic transfer from the heavier cell to the lighter cell over the $k \ge 2$ transferable modes, strictly lowering $n_x^2 + n_y^2$ by $2(|n_x - n_y| - 1) \ge 2$. On $\mathcal{H}_7 \otimes \mathcal{H}_7$, the `(0, 24)` and `(24, 0)` weak-double splits reduce identically to the antisymmetric weak singlet $\frac{1}{2}(|\mathrm{up},\mathrm{down}\rangle - |\mathrm{down},\mathrm{up}\rangle)$ per fair collar bit.

Every write conserves total load $n_x + n_y$ and total electric charge $Q_x + Q_y$, updates the oriented seam flux by the transferred charge, forms a complete CPTP Kraus family across all `1,024` exterior pairs (and across all `300` directed primary checks on $\mathcal{H}_7 \otimes \mathcal{H}_7$), and monotonically lowers the integer Lyapunov unevenness functional

$$\mu = \sum_x (\hat n_x - \bar n)^2.$$

Because $\mu$ is a bounded integer lowered by every strict repair, every finite sphere halts and settles into a quiet load-evened state (`|n_x - n_y| <= 1` on every seam) with zero stranded cells (`100%` observer contact reach) and bit-for-bit confluence across all topological execution schedules respecting local ballot order. Whenever an observer later commits a classical ledger record from the settled screen field, it applies this same local CPTP seam instrument, guaranteeing exact spacelike no-signalling.

## Spinor transport

Let $X_f \in S^2$ be the unit-sphere embedding of the $10\cdot 4^L + 2$ dual corners from the $\ell = 1$ harmonic triplet of the dual corner Laplacian, and let $C_x \in S^2$ be the spherical circumcenter of the three corners bounding cell $x$. The geodesics connecting adjacent circumcenters $C_x, C_y$ are orthogonal to the shared triangle edge of length $\ell_{xy}$, giving an exact Voronoi dual with cell spherical area $A_x$ and geodesic arc $d_{xy}$.

At each cell $x$, a smooth single-valued frame lift $S_x \in \mathrm{SU}(2)$ on $S^2 \setminus \{\text{south pole}\}$ fixes an orthonormal right-handed tangent basis $(e_{1,x}, e_{2,x}, C_x)$. Geodesic parallel transport $U_{\mathrm{geo}}(x \leftarrow y) \in \mathrm{SU}(2)$ defines the strictly diagonal seam spin connection

$$\Omega_{xy} = S_x^\dagger U_{\mathrm{geo}}(x \leftarrow y) S_y \in \mathrm{Spin}(2).$$

Because $S_x$ cancels at every vertex around any closed loop, the spinor holonomy around every five-cell pentagon and six-cell hexagon equals $\exp(\mp i A_f/2\,\sigma_3)$ with zero spurious $\mathbb{Z}_2$ defects, and the sum of face holonomies matches Gauss–Bonnet ($4\pi$) to machine precision.

## Settled-screen Hamiltonian

Around the quiet settled state, unmonitored fluctuations on the complete closed sphere evolve under one static, symmetric, Hermitian local repair Hamiltonian with zero shared-seam slot-ordering ambiguity:

$$H = H_D^{\mathrm{Spin}(2)}(r = 1,\, U_s) \;+\; \mu_0 \sum_x (\hat n_x - \bar n)^2 \;+\; \frac{g_0^2}{2}\sum_s C_2^{G_{\mathrm{SM}}}(E_s) \;-\; \frac{1}{g_0^2}\sum_f \operatorname{Re}\operatorname{Tr} U_f \;+\; \sum_x H_{\mathrm{mouth}}(x).$$

Its four terms use concrete frozen dimensionless constants (`r = 1.0`, `μ_0 = 1.25`, `g_0 = 1.0`, `λ_cyc = 1.0`):

1. **Spinor transport and disagreement (`r = 1.0`):** On the area-symmetrized spinor field $\tilde\psi_x = \sqrt{A_x}\,\psi_x$,

$$H_D^{\mathrm{Spin}(2)}(r,\, U) = \sum_{(x,y)} \left[ -\frac{i\,\ell_{xy}}{2\sqrt{A_x A_y}}\, \tilde\psi_x^\dagger (\sigma \cdot \hat t_{xy}) \Omega_{xy} U_{xy} \tilde\psi_y + \text{h.c.} \right] + \sum_{(x,y)} \frac{r\,\bar a\,\ell_{xy}}{2 d_{xy}}\, \left\|\frac{\tilde\psi_x}{\sqrt{A_x}} - \Omega_{xy} U_{xy}\frac{\tilde\psi_y}{\sqrt{A_y}}\right\|^2_{\sigma_3},$$

where $\hat t_{xy}$ is the unit tangent from $C_x$ to $C_y$, $\bar a$ is the mean geodesic arc, and $U_{xy} \in G_{\mathrm{SM}}$ is the seam gauge link transport. Parity-paired four-component Dirac spinors use $H_4(M) = \tau_3 \otimes H_D(0) + M (\tau_1 \otimes I_2)$, which satisfies $H_4(M)^2 = I_2 \otimes (H_D(0)^2 + M^2 I)$ with zero $O(a m)$ Wilson mass shift.

2. **Load evening (`μ_0 = 1.25`):** The same quadratic unevenness functional minimized during settling enters as a repulsive on-site interaction $+\mu_0 \sum_x (\hat n_x - \bar n)^2$. By an exact Fierz exchange identity on half-filled parity-paired fermions, the Hartree term vanishes at neutrality while the Fock exchange channel produces an attractive chiral pairing interaction $-\frac{\mu_0}{2}\sum_x [(\bar\Psi_x \Psi_x)^2 + (\bar\Psi_x i\gamma_5 \Psi_x)^2]$. Above the universal threshold $\kappa_c \approx 1.07$, self-consistent pairing dynamically opens a fermion mass gap $M \ll \Lambda_{\mathrm{UV}}$ and a composite scalar condensate $\sigma = :\!\bar\Psi\Psi\!:$ without any bare fermion rest mass.

3. **Unified seam flux and cyclic dual plaquettes (`g_0 = 1.0`):** Every exterior seam carries oriented electric flux $E_s$ satisfying local charge balance $\sum_{s \text{ out of } x} E_s - \sum_{s \text{ into } x} E_s = J_x$ in the five-mode cell's trace normalization $\operatorname{Tr}(T^A T^B) = \frac{1}{2}\delta^{AB}$, and every five- and six-cell dual face $f$ carries holonomy $U_f = \prod_{s \in \partial f} U_s$. At the single unified bare coupling $g_0 = 1.0$, $\sin^2\theta_W = 3/8$ fixes the broken-phase electromagnetic coupling automatically to $e = \sqrt{3/8}\,g_0 \approx 0.6124$ ($\beta_{\mathrm{em}} = 1/e^2 = 8/3 \approx 2.667$), placing `U(1)_em` directly in the deconfined weak-coupling photon regime (`<cos Φ_em> = 0.782` on the combined Level 2 pentagon) while `SU(3)_c` carries $3.56\times$ stronger bare electric cost and an exact linear confining potential $V(d) = \frac{2}{3} g_0^2 d$ with zero isolated colored states on the closed sphere.

## Static mouth operator

On `5/6` of exterior seams across Levels 1–4 (`400/480` on Level 2), the two endpoint cells assign different local gateway indices (`es != et`), so a naive global Trotter sweep by gateway slot is ambiguous and breaks `SO(3)` at $O(\tau)$. Instead, family splitting acts strictly inside each cell's twelve-port `G/4` tilt band via the static Hermitian oriented-mouth operator

$$H_{\mathrm{mouth}}(x) = \sum_{k=0}^2 K_{m_k} + \lambda_{\mathrm{cyc}}\left(-\frac{i}{2}\sum_{k=0}^2 [K_{m_{k+1}}, K_{m_k}]\right), \qquad \lambda_{\mathrm{cyc}} = 1.0,$$

where $K_{m_k}$ is the star Laplacian of mouth $m_k$ projected onto the three-dimensional `G/4` band and `(m_0, m_1, m_2)` follow the outward-normal orientation of the sphere. $H_{\mathrm{mouth}}(x)$ is strictly invariant under cyclic relabeling `(0, 1, 2) → (1, 2, 0) → (2, 0, 1)`, conjugates under orientation reversal `(0, 1, 2) → (0, 2, 1)`, commutes identically with $G_{\mathrm{SM}}$ and spatial `Spin(2)` transport, splits `320/320` Level 2 cells into three distinct family rates, and produces a parity-odd Jarlskog CP invariant `J_CP = ±0.0369` on all `216` equilateral `(2, 2, 2)` cells.

## Holographic decoding

There is no observer-independent spacetime and no objective global quantum field theory on a fixed background. Each observer reconstructs its own effective 3+1D de Sitter interior and bulk particle content from finite-patch settled records without `v5`'s $e^{-i L H^3}$ Gaussianizer; separate observers agree strictly across their overlapping comparable records. Normal depth $z$ is conjugate to the timelike excess $q = \sqrt{\omega^2 - k^2}$:

- Conserved bilinear currents $J_0 = :\!\psi^\dagger \psi\!:$ (`Δ = 2`) decode into the $z = 0$ normal electric field $E_z|_{z=0}$ of a 3+1D massless Maxwell photon with spectral weight proportional to $k^2/q$ and static susceptibility $\chi_{J_0}(k) = k/16$.
- Composite fermion-scalar channels $\mathcal{O}_\Psi = :\!\phi\psi\!:$ and purely fermionic three-color color-singlet baryons $\mathcal{B}_\alpha = \varepsilon_{rgb}(\psi_r^T C \psi_g)\psi_{b,\alpha}$ decode into massive 3+1D bulk Dirac fermions with continuous normal-momentum spectra above their relativistic mass thresholds, whereas bare single-cell 2+1D screen fermions stay confined to the boundary (`v_z = 0`).
- Omitting the cubic Gaussianizer preserves $O(1)$ connected three-point couplings on finite patches.
- Finite-sphere measurements on Levels 1–4 differ quantitatively from the self-reference Level 202 sphere; every emergent bulk observable and OpenWave criterion is audited against Level 202 scaling gaps in [openwave/DESIGN.md](openwave/DESIGN.md).

## What is declared

Every setting is registered in [candidate.py](candidate.py) under `PARAMETERS` with frozen numeric values (`r = 1.0`, `μ_0 = 1.25`, `g_0 = 1.0`, `λ_cyc = 1.0`), and every design choice with its matched alternatives is logged in the OpenWave choice ledger [openwave/DESIGN.md](openwave/DESIGN.md). No particle rest mass, mass ratio, mixing angle, background spacetime metric, or gauge group label is placed in `PARAMETERS`.
