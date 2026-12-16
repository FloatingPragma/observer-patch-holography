# A charged reflector can reproduce the three-guide sign split

**A single measured return changes on entry 1235 and stays fixed on 1544 and 21352.** This needs two supplied weak readers between the neutral preparation and a charged contact. The incoming pulse changes the probability of a real electric write under the [v4 release](../../SPEC.md). Both field paths retain their blank transfer. The two preparation contrasts taken separately rule out using the return as a common positive enclosing-ball response.

[Calculation](weak_reflection.py) · [Ideal means](weak_reflection.json) · [Direct field, pulse and contact checks](test_weak_reflection.py) · [Prediction under test](../row_26/profile_area.md)

## 2a · What enters the pilot?

Use the [six registered holders per entry](guide_scale.md), Level 202 r13952, release 20261203-electric-seams-v1, seed 2026120202, manifest SHA-256 da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07. Compare the [F and R inputs](../row_26/crossing_bit.md) just before B, high minus low, on fresh copies. These are simulated follow-ups.

On a release confined to vacancies and neutral 4s, every exchange writes zero electric change. The electric term is independent of the neutral word. The [field-only history argument](../row_26/field_survey.md) therefore applies even with repeated pulses and stops controlled by past field replies. To make the probe interact, change the **measurement** as follows.

1. At holders 4 and 5 resolve the loads. On each occupied stock use the same [booked pulse](../../charts.py) on zero-based cell port 1 at π/6. The 4 becomes a charged 5 with probability \(p=\sin^2(\pi/12)\) by the equatorial weak projector. Resolve the output charges independently and retain every branch. Use a sharp handoff to prepare exactly those two labels. Each conversion requires a local +3 balancing reference in thirds, held through the trial, with the measured seams initially unchanged. This uses the [driven charge convention](../../GAUGE.md#follow-the-input-to-the-detector). Local access to both analyzers, compensation and restarting after the read are supplied. The original material schedule and archived terminal bookings do not implement this sequence by themselves.
2. With charges held, start with zero seam field and send flux \(36\sigma\) times the incidence row of holder 3's slot facing 2, for a fresh fair sign σ. Take one field write. The [signed tap](guide_scale.md) to 4's slot facing 5 is \(a=-1/3,0,0\) in entry order. Thus the 4→5 reading is \(e=36\sigma a\). Retain the complete closed loop and all exterior compensation. The test checks integrality.
3. Stop the field comparison and release **45 alone** for one continuing record. Retain its written electric difference U and hold the charges again. As in the [incident pilot](incident_return.md), keep the stored magnetic input. Read holder 3's original slot after one further field write. Subtract the same launch with 45 held. The resulting Y is \(-aU/3\) because the extra curl is U times the receiving row and one electric-to-electric step contributes \(-CA^{-1}C^\top/9\) off the excited seam, for incidence C and face area A. Each leg has its own supplied start. This uses no simultaneous matter and radiation law or common elapsed-time calibration.

Only the assigned sign and terminal field reading enter the signed mean \(K=\mathbb E[\sigma Y]\). No matter reading selects a trial. The supplied charge preparation disturbs the original source.

## The interaction and a held control

At either end the initial occupied probability is 1/2. Write q for the probability both are occupied before the readers. The chance of a single charged 5 on a specified side is \(\ell=p/2-p^2q\). Opposite a neutral partner, the probability of writing +3 for a 5 on the left is

\[
 P(e)=(g\sin w/w)^2,\quad g=\pi/4,\quad
 w^2=g^2+[(9+6e)/216]^2.
\]

A 5 on the right writes −3 with probability \(P(-e)\). The other cases write zero. Thus \(K=-a\ell[P(36a)-P(-36a)]\). With either reader idle, the term in q vanishes and the source contrast is zero. The same holds if the incident sign reaches the contact only after release, or if the exchange probability is independent of e. Merely adding emission independent of the incident sign cannot account for this contrast.

For each source let ΔK be high minus low. Compare the change of attenuation \(-\Delta K_F+\Delta K_R\) in electric units. Turn the pilot to holder 3's slot facing 4 for a held control, transmitting and listening on that slot. Keep the rest fixed.

| Entry | Main | Twice the incident flux | Turned | Turned e for σ=+1 |
|---|---:|---:|---:|---:|
| 1235 | 1.02617 × 10⁻⁸ | 1.86936 × 10⁻⁸ | 1.02617 × 10⁻⁸ | 12 |
| 1544 | 0 | 0 | 1.02617 × 10⁻⁸ | 12 |
| 21352 | 0 | 0 | 6.60110 × 10⁻¹⁰ | 3 |

Doubling the pilot gives a factor near 1.822 on 1235. A linear gain would give 2. The turned control sees a response on both previously blind entries. The main 1235 sign survives absolute error \(2\times10^{-9}\) per frozen-subtracted signed mean K, since four means enter. These are resolution requirements on ideal predictions. No sample precision is claimed.

## 2b · Why this cannot calibrate area

After a sharp 45 load reading the change of probabilities on 00, 04, 40, 44 is \((c-b)(1,-1,-1,1)\). For F, \(c-b=1/2048\). For R it is \(-1/4096\). Consequently **ΔF = −2ΔR** for every unconditional mean whose subsequent experiment depends on the source only through these two loads. This includes arbitrary further field histories with a fixed conditional apparatus. Coherent comparisons before the load measurement and additional access to source sites fall outside this argument.

No nonzero such pair can satisfy the [nonnegative aperture test](../row_26/profile_area.md), even with a common reversal of detector sign. The response reproduces a positive, zero, zero pattern without moving an aperture, changing a path or identifying any clock delay. It distinguishes a field-sensitive material reflector from an inert neutral release while leaving the physical area and gravity comparison open.
