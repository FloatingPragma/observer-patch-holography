# A spinless chamber resolves a 2:1 optical doublet

Ada and Bea resolved two lines three frequency bins apart. Each observer assigned **0.666667** of the normalized dipole strength to the higher line and **0.333333** to the lower one. Switching off the two scalar potential offsets collapsed the response into one cell. Reversing just the mixture weights exchanged the intensities at the same frequencies. [Registered comparison](PLAN.md) · [Paid books](books.json.gz)

| Mounted preparation | Frequency cells relative to the unsplit transition | Measured normalized strengths |
|---|---|---|
| Both scalar offsets off | 0 | 0.99999987 |
| Each component measured alone | +1 in one exposure, −2 in the other | Each agrees with 1 |
| Two copies at +δ, one at −2δ | +1, −2 | 0.66666684, 0.33333347 |
| Reverse both offsets | −1, +2 | 0.66666674, 0.33333338 |
| Reverse only the copy weights | +1, −2 | 0.33333350, 0.66666668 |

Every cell weight has absolute uncertainty below **0.0000078** under the common positive-spectrum assumption. Cells are one eighth of the sampled frequency period, or **1/256 cycle per chamber appointment**. Frequencies differing by a multiple of 1/32 cycle per appointment alias. The measured cell populations allow unresolved components within a cell.

**The preparation.** The mounted radial chamber has a lowest s mode and lowest p mode joined by the same nonzero radial dipole in each copy. Adding the constant $+\delta$ or $-2\delta$ to the p-sector potential leaves the corresponding wavefunctions and dipole strength unchanged, with $\delta=1/192$ in Hamiltonian units. The acquisition solves each shifted radial eigenproblem, verifies its residual and applies the original two balanced probability analyzers. It averages their two quadratures using copy population times squared dipole matrix element. This prepares an incoherent mixture of scalar subensembles; its mean gap equals the unsplit one at the original 2:1 setting. No spin coordinate or magnetic coupling enters the acquisition. There is no polarimetric or three-axis comparison in these books. [Optical apparatus](../README.md) · [Native acquisition](native.py)

The observers each receive 18 signed words per exposure at the original gain of $2^{20}$. Each exposure costs 330,214 ordinary transfers. On each fresh bank the final word arrives on Ada’s credit 36,493 and Bea’s 73,578. They share the same installed encoder. The holds are chamber appointments; these local reporting credits have no calibrated conversion to the duration of an optical period.

**Resolution check.** Each observer forms $z_t=A_t\overline{A^{\rm off}_t}$ from the signed optical words at nine equally spaced holds, $t=0,\ldots,8$. For fixed positive normalized spectra this is the characteristic function of the difference between independent signal and reference frequencies, in phase per sample. The mounted reference is one line. With $\phi_k=2\pi k/8$, the reader recovers all eight positive-filter means

$$
F_k=\mathbb E\left|\frac18\sum_{t=0}^7e^{-it(\theta-\phi_k)}\right|^2
=\frac18+\frac2{64}\sum_{t=1}^7(8-t)\operatorname{Re}(z_t e^{it\phi_k}).
$$

These filters sum to one. Write $D=|1-e^{8i\theta}|^2$, so $\mathbb E D=2(1-\operatorname{Re}z_8)$ is measured separately. For a frequency whose nearest cell is $j$, every other filter is at most $D/[256\sin^2(\pi/16)]\le D/4$. Thus the weight of any nearest-cell population differs from its filter mean by at most $7\mathbb E D/4$. Frequencies farther than $\pi/64$ from their nearest centre have $D\ge1/16$. Their total weight is below 0.000052 in every exposure. In the 2:1 exposure at least 0.66660 and 0.33327 of the strength therefore lie within **one sixteenth of a bin** of the two respective centres. This also rules out a single shifted line as the cause of the doublet.

The reader uses rational arithmetic, encloses the eighth roots, and propagates half a code of rounding plus the chamber's $5\times10^{-8}$ numerical allowance per optical quadrature. The scalar offsets and copy weights were prepared deliberately. This is a counterexample to inferring spin from the line count, ratio and collapse alone. A common isotropic electric dipole, spin-orbit coupling and a response on the same charged material would be additional physical measurements. [Independent scorer](read.py)

From this directory run `python3 -IBS read.py` and `python3 -IB native.py`.
