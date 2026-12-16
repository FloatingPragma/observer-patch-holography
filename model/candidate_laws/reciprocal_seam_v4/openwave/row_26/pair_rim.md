# Two sources and one surrounding sphere

**One comparison of the sign records gives a vector toward the second source, proportional to both measured energies and to inverse distance squared.** A second comparison uses changes between two clock labels. It gives exactly the same vector on an empty sphere enclosing just the first source. The vector is an observable constructed from the two sources. Its transfer to a body's momentum is the outstanding physical question for this route to OW-26.

[Records](pair_rim.json) · [Calculation](pair_rim.py) · [Bin and sphere checks](test_pair_rim.py) · [Finite implications in Lean](PairRim.lean) · [Unknown bearing](rim_bearing.md) · [One site and the blank control](one_site.md) · [Interaction test](rim_impulse.md)

## 2a · What each team reports

Prepare independent copies of the [signed v4 guide pairs](mark_limit.md) A and B, each with width 1/80. Within each source use two copies with the same hidden sign. Count two continuing writes per sweep on each guide. The apparatus supplies the common label \(s_i=1/8+i/N,\ N=960\), a Euclidean chart of displacements and isotropic directions. Each source has a fixed centre \(X_i\) in that chart. Its placement selects which local record to use. These are calculated expectations of simulated follow-ups. The chart and the clock correspondence are supplied.

Select a survey position \(X=X_A+R n\), with n uniform on the sphere. Independently on each source draw a sky direction ν, use the stop nearest \(s=m-\nu\cdot(X-X_i)\), and report the stop label times the product of the two tap signs. Use fresh copies across settings. The survey normal n and the tap direction ν play different roles. Use **all** attempts, with the separately counted blank probability c for one pair.

Multiply the mean report by \(4N^2/c^2\) to obtain U. Retain ν in the same average to obtain the vector J. The [tap identity](mark_limit.md) makes these exactly \(2\pi\) times the angular means of \(f(s)=s_j h_j^2\) and \(\nu f(s)\), constant in each nearest-stop bin j. At fixed X, \(r=|X-X_i|\), write \(e_r\) for the outward unit direction. Once the entire support lies inside the sampled interval,
\[
 U=\frac{\pi}{r}\int_{m-r}^{m+r} f(s)\,ds=\frac E r,\qquad
 J=\frac{\pi e_r}{r^2}\int_{m-r}^{m+r}(m-s) f(s)\,ds
   = e_r\,\frac{m E-P}{r^2}.
\]
Here E and P are the first and second clock moments from [independent E-path signs](single_stop.md). Uniformity of the direction cosine gives the first factor \(1/r\). Its conditional value \((m-s)/r\) gives the other. Thus at two labels \(m_\pm=1/2\pm8/N\) the **earlier minus later** divided by label separation yields \(\nabla_X U\) exactly. This is a difference of observers' scores. No elapsed cosmic time enters it.

### One appointment

At \(m=1/2\) form, by averaging on the same survey sphere,
\[
 I=R\langle U_A U_B\rangle_n,\qquad
 V=3\langle n U_A U_B\rangle_n .
\]
With \(d=|X_B-X_A|\), \(e=(X_B-X_A)/d\), require the largest occupied bin offsets \(b_i=\max |s-m|\) to satisfy \(b_A<R<d-b_B\). The contact delays use the centres. The **score** uses neither d nor E. The [blank control](one_site.md) isolates exactly how the controller supplies the distance. The first two spherical means of \(1/|de-Rn|\) are \(1/d\) and \(Re/(3d^2)\). Substitute \(t=|de-Rn|\) for \(n\cdot e\) in the uniform cosine integral. The [exact integration](test_pair_rim.py) also checks the case where the sphere encloses both centres. It follows that
\[
 \boxed{I=E_A E_B/d,\qquad V=E_A E_B e/d^2=\nabla_{X_A} I.}
\]
Interchanging the two source roles gives the opposite vector. These equalities predict an entire distance law from the supplied angular timing and bounded support. No inverse-square weight was applied to the reports.

### Two appointments and a control

Keep X fixed in the chart as m changes. Use the two J differences to determine \(a=\nabla U_A,\ b=\nabla U_B\). Compare the outward flux of the bilinear tensor
\[
 T=(a\otimes b+b\otimes a-(a\cdot b)\mathbf1)/(4\pi).
\]
The relative minus sign is forced **within the constant, isotropic, symmetric bilinear class** if the flux is to be conserved through empty regions for all harmonic profiles. Indeed the divergence for coefficients α on the symmetric pair and β on the trace is \((\alpha+\beta)\nabla(a\cdot b)\). A linear harmonic function paired with \(x^2-y^2\) can make this gradient nonzero. This still allows any overall coefficient, including zero.

On the sphere \(a=-nE_A/R^2\), so \(Tn=-E_A b/(4\pi R^2)\). The mean of b is its value at A by harmonicity, also verified by direct integration. Hence \(-\int Tn\,dA=V\). The table gives the component on the survey axis. Both estimates use the measured bin weights. The flux uses separate angular reports from the one-appointment comparison. The minimum survey distance in either test is \(30/960\), covering the edges through \(27.5/960\) including the label and launch shifts.

| B position | R | B shift in sweeps | I | V | Negative outward flux |
|---:|---:|---:|---:|---:|---:|
| 1/16 | 1/32 | 0 | 3052.427 | 48838.831 | 48838.831 |
| 1/8 | 1/32 | 0 | 1526.213 | 12209.708 | 12209.708 |
| 1/8 | 3/64 | 0 | 1526.213 | 12209.708 | 12209.708 |
| 1/8 | 1/32 | 6 | 1545.291 | 12362.329 | 12362.329 |
| −1/8 | 1/32 | 6 | 1545.291 | −12362.329 | −12362.329 |
| 1/16 | 3/32 | 0 | 2034.951 | 14470.765 | 0 |

The shift predicts a factor of 81/80 from B's own clock moment. In the last row both sources are inside, so the flux vanishes. The dipole there is \(E_A E_B\,d e/R^3\). This defeats any identification of the dipole with a conserved impulse on arbitrary surfaces. Another control reverses the ν assignment on B. It reverses the current comparison and preserves the scalar one.

These numbers use analytic angular bin weights and 48-node quadrature on the rim, checked at 72 nodes and against the exact identities. At 1/8 the **raw** axis mean is only \(1.7432\,10^{-10}\). Its difference from the 1/16 mean is \(5.2296\,10^{-10}\), so errors below \(2.61\,10^{-10}\) each separate them at fixed calibration. Products of independent means can be estimated separately at each survey site. No such counting accuracy is claimed. [Four site readings](rim_bearing.md) use much larger individual contrasts on this source class.

A separate [four-report release](four_taps.md) gives a position response with the same radial dependence. It requires a handoff from the sources and leaves the momentum balance below open.

## 2b · From flux to acceleration

The same comparison has a useful action interpretation. Inside a sphere of radius L about A, integrate \(a\cdot b/(4\pi)\) with the measured radial profiles. The answer plus \(L\langle U_A U_B\rangle_{|X-X_A|=L}\) is \(E_A E_B/d\) for **any** \(L>b_A\) in range when the cores are disjoint. Use the actual radial derivatives almost everywhere inside the cores. The two-date formula was checked only in the exterior. The spherical mean of B is constant through A's core. Outside it \(r^2 U_A'=-E_A\), so the radial integral telescopes. For \(L>d+b_B\) the integral alone would be \(E_A E_B(1/d-1/L)\). The boundary term matters.

To get an actual release prediction, fix the ruler and clock from independent comparisons. Let ℓ be length per chart unit, so separation is \(\ell d\) on the specified reference slice. The stipulated de Sitter flat slice gives \(\ell=1/m\) in horizon units. This does not make the guides material rulers. If the effective action for slow separated bodies contains \(+G I/\ell\) in the Lagrangian with stationary coefficients, variation gives a force \(+G V/\ell^2\) toward B. Equivalently the momentum comparison must give the negative outward flux times that gain, including any change of stored field momentum. Require the same source energy to measure A's inertia, a calibrated free release, and an independent coupling. Then the extra acceleration toward B is
\[
 \boxed{\delta a_A=G E_B/(\ell d)^2.}
\]
[Lean](PairRim.lean) checks the algebra from the angular means, the flux sign and this final implication. The [area route](shell_readout.md) would identify \(G=1/(4\eta)\) only with common physical normalization and the stated geometric premises. The [tested independent guides](rim_impulse.md) supply no such interaction. A [shared exchange](rim_contact.md) transfers colour polarization. A [charged probe](rim_probe.md) distinguishes opposite electrical gradients. Neither reading has been identified with spatial momentum. Changing the sign of a proposed coupling or setting it to zero leaves the source comparisons unchanged.

The shortest new test is an independent signed response with B on opposite sides of the same apparatus. Compare a material momentum change, a support impulse with the opposite sign or a theorem fixing that balance on the same release. The difference cancels a common background. Reserve the second separation and the clock shift. Relating these pulse energies to two inertial bodies remains necessary. The [timed path](one_path.md) supplies a separate geometric route with its own premises. Neither route presently measures a physical strength.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.pair_rim` from the research repository root.
