# A light comparison that cancels the passive signal

**The joint proposal gives a source-dependent response even when the held electromagnetic pulse cancels at P. Its sign changes with the incident electric bias.** Assigning each source a new set of fixed face areas in the same linear field update cannot produce these readings.

[Calculation](contact_light.py) · [Predictions](contact_light.json) · [Full gate and derivative checks](test_contact_light.py) · [What one port recovers](outside_words.md) · [Proposed action](../joint_field/ACTION.md)

## 2a · Two biases, one observer

Use the [four-holder trial](outside_words.md) with the [two parity groups](blank_capacity.md) on Level 202 radius 3000, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The first seven visits run unobserved on registered v4. The eighth is GH. With sharp electric links the simulated increments on GH are −.43364433 and −.45446963. The following simultaneous light experiment is a separate proposed extension.

On fresh copies attach common coherent field fluctuations to the translated electric sectors before GH. In circulation coordinates use independent variance 9 per face with the constant direction projected out. A face difference has variance 18. Use the split action and one field write. Let C denote edge by face incidence and s, p the transposed rows for GH, P0. With face unit vector b on the positive side of GH (index 2), supply the two mean displacements
\[
 \delta E=eCb,\qquad \delta\Phi=e(5s-2p)/3 .
\]
The first circulates without a net charge. The second sums to zero. On the two faces of P0 the entries of \(C^\top Cb\) equal those of \(5s-2p\). The incident electric change at P0 is zero. Hence with charges held, the displacements cancel at P0 after the electric part and the magnetic return for **any** fixed diagonal face weights. Only these two faces need the cancellation.

P (1549354416, port 0) reads its first local field write. Subtract a GH-held copy at the same bias. For each bias B take half the difference of these answers at \(e=B+1\) and \(B-1\). Keep all trials.

| B | Selected | Remaining | Selected minus remaining |
|---:|---:|---:|---:|
| 0 | .00002402784 | .00002428850 | −.000000260668 |
| 4 | .00001950871 | .00001941824 | +.000000090472 |

Absolute error below \(2.25\times10^{-8}\) in each raw mean suffices for both contrast signs. These are expectations. No such archival precision is asserted. Any response affine in e with coefficients depending only on the preparation gives the same signed difference at both biases. The measurements distinguish this restriction from the nonlinear electric response. A geometric contribution alongside a material one remains possible.

## 2b · Which derivative of the action is measured?

Let \(D=B_{GG}-B_{HH}, X+iY=B_{GH}\) for the [seventh-visit comparison](outside_words.md). For total incident field y on GH write \(g=\pi/4,\ \chi=1/108,\ d=(2y-1)/216,\ \omega^2=g^2+d^2\). With the vacancy at G or H the link reads \(y-1\) or y. Up to common phase the electric and exchange generator has diagonal \((-d,d)\) and off-diagonal \(-g\). At internal parameter t the mean electric increment is
\[
 Q_t=(g^2D-2gdX)\sin^2(\omega t)/\omega^2
       -2gY\cos(\omega t)\sin(\omega t)/\omega .
\]
Define \(J=\int_0^1Q_t\,dt\). Differentiating the first unitary U with respect to y gives \(iU^\dagger\partial_yU=2\chi\int_0^1U_t^\dagger E_{GH}U_t\,dt\). Subtracting the held action leaves \(2\chi J\) in the mean. Changes on idle links give the same derivative on the two arms and cancel. The integration variable never acts as an observer clock.

The resulting flux difference is \(-sJ/3\). The magnetic step gives P0 the electric difference \(-J/9\) because \(p^\top A^{-1}s=1\). Take the expectation over \(y\sim\mathcal N(e,18)\). At zero mean the ratios of mean terminal increment to mean J are 2.08216020 and 2.05147222. The [invisible direction](outside_words.md) keeps this entire contact fixed despite changing the required entropy response.

The calculation uses interval arithmetic and Gaussian moments through order 36. For 17 terms of the cosine and sine expansions the error in either mean is at most
\[
 4^{17}\mathbb E[(\omega^2)^{17}
 (2(2+d^2)/36!+1/35!)] <10^{-31}.
\]
Here \(|g^2D-2gdX|\le 2+d^2\) and \(|2gY|\le1\). The test independently differentiates the full 24-dimensional electric gate and integrates with Gaussian quadrature.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.contact_light` at repository root.
