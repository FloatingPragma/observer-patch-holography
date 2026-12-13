# How much energy must the signed ten carry above the lowest mode?

**The twenty calibrated returns put a lower bound of 2.6270 radians per four-count sweep on the mean excitation of every normalized launch in the 22-column span.** This covers any coherent combination of the six original launches and sixteen separated controls, on the same apparatus. Neither an unknown energy origin nor a different choice of whole turns can reduce the bound.

[Calculation](mean_floor.py) · [Integer bounds](mean_floor.json) · [Checks](test_mean_floor.py) · [Twenty return measurements](phase_price.md) · [A smaller test for three reports](../row_02/launch_floor.md)

Use the [same twelve holders and signed preparations](free_beat.md#one-guide-two-choices-of-preparation) on Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Each holder counts four continuing records per sweep. The holders compare a bypass with a free release on fresh copies using two port settings. The recorded rates include all misses. The release and interferometer are simulated follow-ups on the recorded wiring.

## What this measures

Let U be the closed repeatable sweep, V the isometry preparing the compared columns and Lₖ = V†UᵏV. One coherent phase reference per delay suffices. A common scalar phase at each delay drops out of the operator norm. A different phase for each preparation inside a matrix element needs a calibration.

For a Hermitian generator K giving U up to a phase, subtract its lowest eigenvalue. Every remaining energy x is nonnegative. In each launch we bound the mean x. This is a relative energy for the stroboscopic description. The time-dependent work of visiting contacts, a field subtraction and a free-body rest mass are separate comparisons.

| Allowed launch | Simple norm bound in radians per sweep |
|---|---:|
| Neutral nine with companion, three inputs | 2.6092 |
| Positive nine with companion, three inputs | 2.5847 |
| Their coherent span | 2.5358 |
| Sixteen separated preparations | 2.3761 |
| All twenty-two inputs | 2.3689 |

The bounds include preparation and localization. **Subtracting two lower bounds cannot order the bodies by mass.** Both classes retain the mobile companion, and the separated controls can interact again. A single stationary line in the launch space would allow zero by choosing it as the lowest line. The measured matrices exclude that possibility for these preparations.

## A finite proof using just the reported moments

Set N = 21. Interpolate the numbers tⱼ = 2πj/N at j = 0,…,N−1 by a real trigonometric polynomial T of degree N−1. Require T′(tⱼ) = 1 for j > 0 and T′(0) = 1−N. In the convention T(x) = c₀ + 2 Re Σ cₖ exp(ikx), take

    c₀ = π(N−1)/N,
    Fₖ = −(2π/N)/(1−exp(−2πik/N)),
    cₖ = [i + (N−k) Fₖ]/N,       1 ≤ k < N.

Indeed Fₖ is the normalized discrete Fourier coefficient of the grid values. The two coefficients at frequencies k and k−N add to Fₖ and their derivatives add to −1. The constant derivative term vanishes. These are exactly the Fourier data of the stated derivative samples.

For 0 ≤ x ≤ 2π put D(x)=x−T(x). It vanishes at the N grid points. Its derivative vanishes at the N−1 nonzero points and at least once between each consecutive pair by Rolle's theorem. This exhausts the 2(N−1) possible zeros with multiplicity of a nonzero trigonometric polynomial of that degree. Thus all these zeros of D′ are simple. D′(0) = N, so D rises then falls back to zero in each intervening interval and increases in the final interval. Hence D ≥ 0. Periodicity of T extends the bound to all nonnegative x.

Averaging over the generator's energy readings therefore gives

    mean x ≥ mean T(x) ≥ c₀ − 2 Σ |cₖ| ‖Lₖ‖.

This inequality needs no finite upper energy cutoff or specific count of modes in the full sector. The subtracted ground phase affects no norm. Twenty-one equally weighted equidistant phases have vanishing moments at these delays and can attain c₀. A stationary control returns norm one at every delay and fails to give a positive bound.

## A stronger bound with one common origin

A sweep generator has a single ground phase φ. When the port settings are calibrated consistently over all delays, exp(−iL) = exp(iφ) U for the ground-subtracted generator L. Compress T(L) to the full launch space. The resulting Hermitian matrix is

    H(φ) = c₀ I + Σ [conjugate(cₖ) exp(ikφ) Lₖ + adjoint].

The smallest eigenvalue at any phase bounds the excitation of every input from below at that phase. On a grid of 512 equally spaced phases the integer test below verifies H > 2.62730 I before the matrix allowance. This version requires the same phase standard at different delays. With unknown unrelated offsets at each delay the simple norm bound still applies.

The error from the data and rounded coefficients is below .00005 in operator norm. The second derivative norm is bounded by 2 Σ k² |cₖ| ‖Lₖ‖ < 8. For every fixed input, linear interpolation between adjacent grid values gives error at most 8 (2π/512)² / 8 < .0002. This argument takes no derivatives of the smallest eigenvalue at a crossing. The combined bound exceeds **2.6270** on the entire circle.

There is also an upper bound on the **minimum achievable by choosing a lift**, for each launch separately. Group equal phase lines and let wᵢ be the weights. Choose a ground line i with probability wᵢ and take the nearest nonnegative directed angles from that line. Opposite angles for distinct lines sum to 2π. The mean over cuts is π(1−Σ wᵢ²), so at least one cut gives less than π. The [six-line argument](../row_02/launch_floor.md#a-bound-independent-of-the-choice-of-whole-turns) applies in any finite dimension. Thus the minimum over unrestricted logarithms lies between 2.6270 and π. This is no upper bound on the actual lift, and different launches need not minimize on the same cut.

## Errors and verification

The [port probabilities](phase_price.json) have absolute allowance 10⁻⁷ including rounding. Each complex entry has error below 3 × 10⁻⁷, so add three units per column in a square block with unit 10⁻⁷. For the rounded real representation A of each complex integer block, a numerical singular value proposes an integer r. Fraction-free elimination checks every leading minor of r²I−AᵀA is positive. The reader uses interval trigonometry to verify the rounded upper bounds for |cₖ| and a lower bound for c₀. The final subtraction uses integers.

For the grid calculation each coefficient component, including its phase rotation, is rounded to within one unit of 10⁻⁷ by interval arithmetic. With u = 10⁻⁷ the grid operator error is below 2u Σ (66 |cₖ| + 2 ‖Lₖ‖), using the certified norm bounds including data error. In units u², take the real representation of the integer matrix after subtracting 2.62730 I. Propose a rounded triangular factor. Subtract its product with its transpose and require strict diagonal dominance with a positive diagonal. This verifies the matrix independently of the floating-point proposal. At most 44 columns of factor entries bounded by 2/u, and matrix entries bounded by 4/u², keep even the absolute row sums below 44 × 180/u² < 2⁶³. The preceding integer assembly uses at most 80 products of factors bounded by 2/u and 1/u per entry. The conclusion is conditional on the stated measurement, alignment and release assumptions.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
python -B -W error -m "$p.mean_floor" --mounted
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_mean_floor" "$p.test_phase_price"
~~~
