# How much weight can a single frequency carry?

**Less than 23.2% on any one line, and less than 45.6% in any interval one radian wide per sweep.** These bounds hold for every superposition of the six signed launch columns on the twelve-holder release. They use a single yes-or-no question at each stop and require no phase reference between stops.

[Binary probabilities](spread.json) · [Rational bounds](spread.py) · [Independent tests](test_spread.py) · [Free release](escape.py) · [Complex return comparison](memory.py) · [Row 13](README.md) · [Row 15](../row_15/README.md)

## What the holders compare

Use the [registered release](../../SPEC.md#the-local-comparison) on the twelve holders from 1557806156 to 1557806862 listed in the receipt. The wiring comes from Level 202, run `level202-r7904`, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are calculated follow-ups using the [same six launches and propagations](escape.json). The archive supplies the wiring. Each holder counts continuing local records from release, including waits. The four successive matchings in the receipt define one sweep. Use fresh copies at counts 4, 8, 12, 16 and 20.

At launch the two endpoints are vacant. The interior ten hold six colours, two uppers and two lowers. The path has zero incoming field, the prefix charges as electric writings and a fixed exterior. Use the [signed preparations](../../research/contact_price/SPLIT.md). N has one upper among the first three weak labels, P one lower. The initial companion balances the charge and is free to exchange. Fixing which of the three triples holds the minority label gives three columns in each class. Within each column keep the signed superposition of all 27 weak placements and the same six-colour tensor. Call the resulting isometry V.

The binary question asks whether the terminal preparation passes the projector VV† onto the six **original** columns. This includes returning to the same occupied interval, signed placements, colour tensor and electric writings. One implementation would coherently undo the preparation circuit and test for membership in its six input addresses. Joint access to this detector and accurate relative phases at launch are assumptions. An intervening record of positions or of which launch occurred could change the result. A failure includes a translated or deformed packet. It need not mean that a body broke up.

## From binary frequencies to five bounds

Write U for one full sweep and Aⱼ = V†UʲV. The return probability on unit input x is x†Mⱼx with Mⱼ = Aⱼ†Aⱼ. The simulation uses Aⱼ to predict the probabilities. Only the following 36 probabilities per stop enter the certificate.

* Use the six unit inputs to read the diagonal.
* For each pair i < k use (eᵢ + eₖ)/√2 and (eᵢ + i eₖ)/√2. Subtract the mean of the two diagonal readings from the first and subtract the second from that mean. These give the real and imaginary parts of Mᵢₖ.

Allow simultaneous absolute error 10⁻⁵ per probability plus rounding to the nearest trillionth. With total error ε the diagonal error is at most ε and each off-diagonal error at most 2√2 ε. The Hermitian operator error is at most the maximum absolute row sum, bounded by (1 + 10√2) ε < .00016. This is a conditional tolerance. No experimental shot precision is inferred.

| Local count | 4 | 8 | 12 | 16 | 20 |
|---|---:|---:|---:|---:|---:|
| Upper bound bⱼ on ‖Aⱼ‖ | .185 | .027 | .026 | .021 | .022 |

For each stop the [integer test](escape.py) reconstructs I−Mⱼ from the complementary probabilities and checks positive leading principal minors after subtracting (1−bⱼ²+.00016)I. Thus ‖Aⱼ‖ < bⱼ survives the stated error. Unknown common phases of the returns cancel. In fact any unitary rotation within the terminal six-dimensional output leaves Mⱼ unchanged.

## What the bounds imply for every phase origin

Let μ be the spectral probability distribution of U on Vx with any unit x. Choose any phase centre and call the angle relative to it δ, modulo 2π. For j = 1,…,5 the absolute value of the jth Fourier moment of μ is |x†Aⱼx| ≤ bⱼ. The same holds for mixtures. Thus the expectation of any polynomial c₀ + 2 Σ cⱼ cos(jδ) of degree at most five lies between c₀ ± 2 Σ |cⱼ| bⱼ.

**Upper bounds.** For Dₘ = |Σₖ₌₀,…,ₘ₋₁ exp(ikδ)|² the upper bound is m + 2 Σⱼ₌₁,…,ₘ₋₁ (m−j)bⱼ. At the centre D₆ = 36, so any single phase, including its full degeneracy, has weight below 8.35/36 < .232. On |δ| ≤ ½, D₄ ≥ [2 cos(¼)+2 cos(¾)]². Dividing the expectation bound 5.270 by this minimum gives weight below .456. The calculation bounds both cosines from below with their Taylor polynomials through degree six.

**A lower bound everywhere.** Put z = exp(iδ) and form

    H = (cos δ − .81) |2 + 4z + 5z² + 4z³ + 2z⁴|².

The coefficients c₀ through c₅ are (3.35, 5.14, 6.84, 7.04, 4.76, 2). The expectation is at least .42484. Outside |δ| < π/5, H ≤ 0 since cos(π/5) < .81. Everywhere H ≤ .19 × 17². Consequently **every arc one fifth of a circle wide has weight above .0077**.

## Conditional energy spread with the same inventory

Grant a time-independent Hermitian generator K in phase units per matched count with U = exp(−4iK). The test does not require choosing a logarithm branch. For any reference energy e let δ be the principal angle of 4(K−e) on each eigenline and set s = (1−cos δ)/2. Then

    16(K−e)² ≥ δ² = 4 arcsin²(√s)
                  ≥ 2 Σₖ₌₁,…,₅ (4s)ᵏ / [k² binom(2k,k)].

For the last inequality f(s) = 4 arcsin²(√s) solves s(1−s)f″ + (½−s)f′ = 2. Its series starts at 4s. The coefficient ratio aₖ₊₁/aₖ = k²/[(k+1)(k+½)] gives the displayed positive series on [0,1), with the lower bound at 1 by continuity. Expand 4s = 2−z−1/z. The Fourier bound on the truncated polynomial gives a mean at least 9640733/4200000. Hence **the rms deviation from any e exceeds .3787 radians per matched count**, including when e is the mean.

Every launch and every terminal alternative has the same total inventory. Any constant price per occupied site or per upper shifts the phase origin and leaves all bounds intact. Even a perfect calibration of that origin would leave this spread. A stationary line for the whole launch is excluded. A stable internal excitation with a spread of momenta, an unresolved companion or a coherent sum of several energies remains possible. The comparison supplies neither a lifetime nor an absolute rest energy for either nine.

## Controls and replay

A stationary six-dimensional input fails the test. A hidden coherent return can also fail even if the six individual launch probabilities pass. Conversely a six-step cyclic shift gives zero return at all five stops and a perfect recurrence at the sixth. This control illustrates why the bound cannot establish irreversible decay. The tests also evaluate all three interval and spread claims on two [distinct unitary continuations](memory.py) of the measured moments. Those are mathematical controls.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.spread"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_spread"
~~~
