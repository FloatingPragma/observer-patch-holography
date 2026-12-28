# Two scalar frequencies reproduce the spin-half Ramsey reading

Ada and Bea each measured **$S=1$ within 0.000012** on an equal mixture of two scalar radial transitions. Either component alone gave **$S=0$ within 0.000007**. Adding the same phase per interval to both components preserved the result while changing the raw first visibility by more than 0.30. [Registered controls](PLAN.md) · [Native books](books.json.gz)

The bounded Level 202 chamber supplies the lowest s and p radial modes, their dipole and two balanced analyzers. Each reports the real and imaginary parts of the normalized transition visibility at 0, 32 and 64 chamber appointments. The two scalar p potentials have offsets $\pm1/144$ in Hamiltonian units. The two transition phases therefore accumulate opposite increments of $\pi/3$ per 32 appointments in addition to their common carrier phase. A further scalar offset of $1/240$ adds a common phase increment of magnitude $\pi/5$. The apparatus directly solves each radial eigenproblem and averages normalized dipole responses over the supplied mixture. [Chamber calibration](../../../../joint/spectroscopy/README.md) · [Acquisition](native.py)

| Preparation | Interval for $S$ from each observer’s own book |
|---|---|
| Off | [−0.0000065, 0.0000063] |
| Positive offset alone | [−0.0000069, 0.0000058] |
| Negative offset alone | [−0.0000063, 0.0000065] |
| Equal mixture | [0.9999890, 1.0000101] |
| Common shift alone | [−0.0000059, 0.0000068] |
| Equal mixture and common shift | [0.9999897, 1.0000109] |

Each zero-hold report is $(1,0)$. From the one- and two-hold visibilities the independent reader computes

$$
S=|m_1|-\frac{\operatorname{Re}(m_2\overline{m_1}^{\,2})}{|m_1|^2}.
$$

It encloses each complex error by twice the sum of a half-code at gain $2^{20}$ and the chamber’s $5\times10^{-8}$ numerical allowance per coordinate. It propagates those radii through the measured nonzero first visibility. Both observers finish each report train at their respective credits 14,317 and 29,514. The six exposures total 788,964 paid transfers. They use the same encoder; chamber dwell and local reporting credits are separate measurements. [Reader](read.py)

The equal mixture has visibility $e^{ik\phi}\cos(k\pi/3)$ at integer hold $k$. It can match the ideal unpolarized spin-half trace on this one sequence for every $k$. The chamber implements scalar detunings through elapsed exposure. The [spin inference](../RAMSEY.md) requires an independently calibrated intrinsic spatial rotation and isotropic enrollment of the same charged material.

From this directory run `python3 -IBS read.py` and `python3 -IB native.py`.
