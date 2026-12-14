# Which charge transfers survive a change of clock reference?

**Observers at the last pair can resolve two different frequency distributions even after removing the end charge price.** Within .2 radian per sweep of zero, a colour transfer has over 23.8% of its weight and a lower transfer under 15.4%. Around one radian the ordering reverses. The reconstructed frequencies belong to the supplied guide. They do not establish a physical momentum threshold or intrinsic running.

[Sign probabilities](scale_probe.json) · [Replay](scale_probe.py) · [Checks](test_scale_probe.py) · [Earlier transfer clock](../threshold_readout/sector_clock.md) · [Charge price ambiguity](../row_15/companion_gap.md)

## 2a · Two transfers from the same launch

Use the [held neutral N line](../row_15/nine_meter.md) on the signed ten of release 20261203-electric-seams-v1, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. This is a simulated follow-up. Retain zero exterior, parked faces, all electric waits and writes. Each holder counts A through D as four continuing records. Omit exchange 8 from the full layer list in the receipt. Keep every attempt.

At 1557806850 and 1557806862 (8 and 9), measure the sign of full exchange S including the electric write. Preserve all alternatives within each answer. Wait n sweeps from 0 through 32. Read the sign again, now distinguishing the unordered pair upper and lower or upper and any colour. Score the product of the signs in each channel, zero for a miss. On fresh copies first give the non-upper at 9 the phase −i just before the final sign. Add i times this second score. The receipt stores joint rates in trillionths, ordered by channel (lower, colour), quadrature (ordinary, phase), last and first sign (plus then minus, first sign fastest).

The first nine change charge from zero to Q = +1 or −1/3. These sectors are separate while exchange 8 stays parked. For launch x with multiplier λ, v the corresponding sector of Sx and U its sweep, the complex score is

    Z(n) = ⟨v,(U/λ)ⁿv⟩.

Subtracting the two first-answer density matrices gives (Sxx†+xx†S)/2. The tagged final sign pairs just the corresponding exchanged part with x. The two quadratures retain its complex overlap. The two Z(0) are .069642 and .780414. Dividing each sequence by its own Z(0) gives moments of a positive unit-weight distribution of transfer angles modulo a turn, with convention exp(−inθ). The weights include the transition strengths of this detector.

## An independent reference and a control

On separate trials also hold exchange 7. Start with upper at 9, the requested companion at 8, upper at 7 and lower at 6. The two sharp layouts in order use 1111115454 and 1111155414, with 1 denoting a positive colour, 4 an upper and 5 a lower. Keep the first direction in the five-dimensional colour basis. The first eight evolve identically on both branches because S preserves all incoming cuts except 8. The two end occupations stay fixed after the sign. The extra electric price per sweep is 4(3Q)²/108. Hence the reference score is exp(−inQ²/3). Divide each normalized live score by its own normalized reference to obtain z(n). This translates the frequency origin using a measured phase. Any additional constant phase per end sector shared by the two trials cancels.

* An extra price .2Q or .15Q² each sweep leaves both corrected sequences unchanged. Even without a reference, multiplying the normalized lower sequence by the cube of the colour sequence cancels .2Q since 1+3(−1/3)=0. The quadratic control multiplies that product by exp(−.2in) after n sweeps.
* In a changed rule add Q² radians only on a positive answer at 7 after each sweep, coherently and without writing that answer. This preserves stocks, colour symmetry, routing and the end hold. The first parked scores stay the same because 7 can receive only an upper or lower during that sweep. The first live product changes by over .16 in complex distance. At a later delay a parked contrast drops below .1, rejecting the pure phase calibration. This is a control for dependence on neighbouring matter.

## Finite bounds without resolving individual lines

For a trial centre c compute

    W(L,c) = [L + 2 Re Σₙ₌₁…L₋₁ (L−n) exp(inc) z(n)] / L².

It averages [sin(Lu)/(L sin u)]² over the distribution, where 2u is circular distance to c. This follows by squaring the uniform sum of L phases. On the band of radius .2, the kernel for L=12 exceeds .605 by monotonicity up to its first zero. For L=25 it stays below .060 outside the band. On [.1,π/25] use monotonicity. On [π/25,.165] bound the amplitude by (u−π/25)/sin u, increasing there. Beyond .165 use 1/(25 sin .165). Thus the weight lies between (W(25,c)−.060)/.940 and W(12,c)/.605.

| Centre in radians per sweep | Channel | W(12,c) | W(25,c) | Weight bound |
|---:|---|---:|---:|---:|
| 0 | Lower | .092396 | .055428 | < .154 |
| 0 | Colour | .416465 | .284359 | > .238 |
| 1 | Lower | .283149 | .244585 | > .196 |
| 1 | Colour | .115237 | .062452 | < .191 |

The centres and windows are exploratory. The bounds are deterministic. For the sum of one lower and three independent colour transfer angles the moments are products. With L=33 replacing each product by its magnitude gives an upper bound below .047 on W at **every** centre. A single line contributes its full weight at its own centre. This limits the weight of any line in this sum, including degeneracies. It makes no claim about four interacting excitations.

Allow 10⁻⁶ absolute error on every simulated joint probability including rounding, with the specified preparations and operations exact. A complex score has error at most d = 4√2 × 10⁻⁶. The normalized errors are at most 2d/(.0696−d) live and 2d/(1−d) parked. Dividing by the reference adds these errors and divides by at least one minus the parked error, giving less than .0002. The W weights sum to one. The product error is below .001 by expansion. All stated bounds include these allowances.

An exploratory application of the [stationary selection](../row_15/nine_meter.py) to the colour companion failed its required separation of .1 between the two smallest duration readings. The transfer bounds above include the whole channel and require no such selection.

The reference isolates one nuisance phase. It cannot assign a unique rest energy to an individual charge or turn a prepared transition into a free charged threshold. A scale comparison can now check both frequency bands against independent propagation and spatial calibration. A difference between their weights alone measures the source and detector together.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$p.scale_probe"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_scale_probe"
~~~
