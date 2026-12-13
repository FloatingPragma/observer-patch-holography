# Can the same compact signal be weighed in flight and by its phase?

**Yes, for a signed kinetic coefficient.** On the Level 4 guide a small
positive phase gradient makes the centre of the compact pair move backwards.
After 32 sweeps the two-position reports give inverse inertia −0.250163.
An independent return-phase comparison gives −0.248239. The values differ
at the specified precision. Both approach −1/4 in the controlled limit below.
The negative sign is the curvature of a band maximum. No interpretation
as negative gravitational mass or an absolute rest energy follows.

[Simulated records](packet_kick.json) · [Calculation](packet_kick.py) · [Checks](test_packet_kick.py) · [Earlier pulse and collision](../rest_reference/packet_clock.md)

## Apply the impulse to a fixed preparation

Use the [200 holders from 4174 to 175](../rest_reference/step.json) of
Level 4, seed 2026120113, release 20261203-electric-seams-v1, manifest
SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6.
The wiring and priorities come from the archive. All launches and
measurements here are simulated follow-ups. The two neutral uppers
share the zero-field path with vacancies and a fixed exterior.

Use the same isolated target as in the [collision comparison](../rest_reference/passage.md).
Take its high-branch packet v centred at index 100 with width parameter
.034. For a pair of upper reports at 0 ≤ x < y < 200 let

    X = (x+y)/4 − 50,      vₖ(x,y) = exp(i k X) v(x,y).

X is the centre in two-site cells relative to index 100. Both ranks
participate equally. Apply a supplied phase gradient before release,
keeping every position probability and the entire initial separation
distribution unchanged. This is a prepared impulse in cell phase,
with no claim of a force or a momentum transfer from a physical probe.

Apply the [inverse priority alignment](../calibration/INVARIANT.md)
before release and the fixed forward analyser after the stop. Each uses
664 comparison gates in 11 layers outside the flight. Each holder counts
its own continuing records including waits. Five matched counts make a
sweep. The [Collider replay](../rest_reference/passage.mjs) checks all
three main launches against the true priority order at 160 counts.
The prefix identity permits calculating every aligned stop using the
alternating two-layer sweep V. The reports below refer to that analyser.

**Check the gradient independently.** On fresh launch copies interfere
idle with a two-site shift towards smaller indices, realized by a
permutation of whole stocks. Give zero score to wraparound outputs.
With a calibrated phase t = 1 or −i, the two port probabilities sum
|vₖ(x,y) ± t vₖ(x+2,y+2)|²/4 over y < 198. Their differences give the
real and imaginary parts of the translation overlap. Its ratio to the
zero-kick overlap is exp(i k). The modulus exceeds .99. A coherent
permutation comparison needs its own apparatus. The three prepared
impulses at each strength are 0,+k,−k with calibrated reversal.

## Two measurements with all attempts counted

At sweep n on independent copies read both positions, including wide
separations. Use their mean Xₙ(k). In the second experiment use the
[four phase settings and bounded address scores](../rest_reference/packet_clock.md#a-clock-from-terminal-addresses)
with the kicked template vₖ and the same two-upper uniform reference.
The measured complex contrast is Aₙ(k) = ⟨vₖ,Vⁿvₖ⟩ on that reference.
The score weights use only the launch. Recording which arm was used
erases the contrast. No in-flight detection occurs.

    Recoil = [Xₙ(k) − Xₙ(−k)] / (2nk)
    Phase  = −arg[Aₙ(k) Aₙ(−k) / Aₙ(0)²] / (nk²)

Both estimate the second derivative of sweep angle in cell units.
Each cancels a common phase per upper. The phase uses the principal
angle over the small kicks studied. No unwrapping of a rest line enters.

| Sweep | k | Recoil | Phase | Minimum probability y−x ≤ 4 |
|---:|---:|---:|---:|---:|
| 1 | .06 | −.069631 | −.069642 | .99843 |
| 8 | .06 | −.265911 | −.265951 | .99843 |
| 16 | .06 | −.239794 | −.239374 | .99828 |
| 32 | .03 | −.250344 | −.248309 | .99843 |
| 32 | .06 | −.250163 | −.248239 | .99843 |
| 32 | .12 | −.249502 | −.247962 | .99818 |
| 36 | .06 | −.247345 | −.244789 | .99820 |

At 32 sweeps and k = .06 the initial centre .25 moves to −.230313
or .730313 on the two opposite preparations. At every complete stop
through 36 the three compact fractions exceed .99816. As a control,
keep every single-upper operation but change the adjacent double-occupancy
phase from 1 to −i on the aligned guide. The unpushed compact fraction
at 32 drops to .73783. This is a changed interaction. The readings do
not identify a continuously observed trajectory.

The 20–36 window describes the later part of this run. The receipt
includes every earlier stop for the main kick. Both signed estimates
stay within .0082 of −1/4 throughout that window including the error
allowances below. An estimate from just the first sweep misses badly.
The nonzero difference between the readings at 32 also survives those
allowances. A finite pulse can change its internal motion when kicked.

## Why the two procedures have one limit

This part concerns the alternating infinite extension. It uses the
[ordered two-upper modes](../../research/strings/README.md) and
[their dispersion](../calibration/INERTIA.md). Use the centre X in the
Fourier factor exp(iPX), leaving a relative vector u(P) of unit norm
per two-site cell. Near P = 0 the compact high branch obeys

    V(P)u(P) = exp(−iE(P))u(P)
    E(P) = 2 atan(1/2) + 2 asin(cos(P/2)/√5)
         = E(0) − P²/8 + O(P⁴).

The relative amplitudes and their first derivatives are square summable
uniformly near zero. The gap tails in the ordered formula are geometric
with ratio bounded away from one. Differentiation, including the change
to the centre phase, costs at most a polynomial in separation. V(P)
has a bounded derivative because a sweep moves the centre a bounded
distance with finitely many incoming words per output.

Prepare a smooth normalized packet on |P| ≤ σ. Translating by the kick
in momentum space puts u(P) at Q = P+k. Decompose it there as
a u(Q)+r with r orthogonal to u(Q). Then ‖r‖ ≤ C|k| and
1−|a|² = ‖r‖². In particular the kick does not assume that the pair
instantly relaxes onto a new stationary mode.

* **Return.** For W = V(Q)ⁿ and λ = exp(−inE(Q)), orthogonality gives
  |⟨u(P),W u(P)⟩−λ| ≤ 2‖r‖². Averaging over the original packet gives
  Aₙ(k) within O(k²+n(|k|σ+σ²)) of exp(−inE(k)). The analogous error
  at zero is O(nσ²). On the small-angle branch the phase estimator
  therefore differs from E″(0) by O(k²+1/n+σ/|k|+σ²/k²).
* **Drift.** In this convention X acts by i∂ on the packet coefficients.
  Subtracting the initial mean leaves the average of iW†W′, where prime
  means Q derivative. Its diagonal expectation on u(Q) is nE′(Q).
  Differentiating W u = λu gives W′u = λ′u + (λ−W)u′. In the matrix
  element against r the first term drops out after applying W†, and
  the second costs at most 2‖r‖‖u′‖. The r,r term costs O(nk²) since
  ‖W′‖ ≤ n‖V′‖. Thus the drift per sweep differs from the average
  of E′(P+k) by O(|k|/n+k²). Taking the signed difference gives
  E″(0) with error O(1/n+|k|+σ²) by the even expansion of E.

Take σ = o(|k|), k → 0, n → ∞ and nk² → 0. Both readings then tend
to −1/4, or signed inertia −4 sweeps per squared cell. No spectral gap
to every scattering mode was assumed. Relative localization survives
since the orthogonal error has norm O(|k|) at every sweep and the
retained branch has uniform geometric tails. The packet broadens in
centre position as it narrows in momentum. This argument gives no
exact limit at fixed width or fixed guide length.

## Finite size and accuracy

For the actual 200-site input, independently embed its support among
74 extra vacant positions on each side, preserving parity. The aligned
two-layer sweep moves each rank at most two positions. Therefore through
36 sweeps this padded evolution equals that of the same finite launch
on the infinite extension. At all reported stops the two inverse-inertia
estimates on the original and extended guides differ by less than 10⁻¹⁰
numerically. This comparison concerns the prepared packet and the stated
window. It gives no such bound for a sharp launch at an end.

Assume absolute error 10⁻⁷ on each translation-port probability and each
real phase score, and 10⁻⁶ on each X/50 mean. These are tolerances, with
exact preparation, alignment and norms. They are not sampled error bars.
The kick error is at most 2 asin(2√2 × 10⁻⁷/.99). Each return has complex
error at most 54√2 × 10⁻⁷. Divide that bound by the minimum visibility
and take arcsine for the angle error. For n ≥ 20 use four such angle
errors in the phase numerator and two centre errors in the drift
numerator. Take the smallest allowed k in the denominators and include
their change on the central estimates. At k = .06 the resulting errors
are below .000432 and .000045 respectively. None provides a physical
calibration to mass or a proof of a massive relativistic dispersion.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_02
LDC_ROOT=../large-defect-collider .venv/bin/python -B -W error -m "$m.packet_kick" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_packet_kick"
~~~
