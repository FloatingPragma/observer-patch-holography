# Can ordinary electric readings replace the coherent control?

**For a prediction of the field action on a specified preparation, yes.** In one experiment the charge stays at 10. In the other two it visits 11 or 13 for one count, then comes home. The electric differences at the two links predict how much interference would survive. With the field scale supplied independently, the predicted visibilities are .991886 and .990763. The [three-stop comparison](#how-to-test-the-preparation) checks the required preparation without assuming Gaussian statistics or stationarity. It uses a wider set of receivers.

[Field differences](electric.json) · [Decoder](electric.py) · [Preparation and controls](floor.json) · [Three stops or one link](floor.py) · [Independent checks](test_electric.py) · [Lean identities](Work.lean)

These are calculated predictions on the same [Level 1 apparatus](README.md#the-preparation), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The Collider supplies the free electric responses. The oscillator calculation supplies the proposed fluctuation readings. The initial archive contains neither experiment. No measurement here identifies a particle or changes the registered release.

## What the two contacts determine

Use A = 10–11, B = 10–13 with outward orientation at 10. Each trial uses the fixed initial charges, the same field preparation and one free step per matched count. The signed write J = 3 lasts just the first interval. Complete the inverse write before measuring. The receivers subtract the corresponding idle reading at each stop. Sharp whole exchanges suffice. Neither an arm superposition nor a comparison of two exterior phases is required for this procedure.

Use the [electric calibration](../local_energy/BRANCH.md) χ = 1/108, transferred to this clock. The source specifies it. The [fringe test](README.md#calibrating-on-a-and-predicting-b) can infer it separately. Changing the bracket while holding the classical response fixed changes the fluctuation prediction.

For each positive mode let u be its normalized electric direction, λ its eigenvalue of K, and cos θ = 1 − λ/2. The field follows the [second-order free recursion](../joint_field/LINES.md#exact-test-of-visibility-and-transfer). A unit stay on a contact i gives an electric difference of −J Kᵢⱼ at j upon return and zero at the previous blank stop. Thus for a separation t and either pair of contacts,

    R_t(i,j) = −χ J δE_t(i,j)
             = Σ χ J² uᵢ uⱼ λ sin(tθ) / sin θ.

Extend R to negative t by oddness. This determines the causal part of the [effective action](ACTION.md#eliminating-the-field-without-discarding-its-response). On the minimum preparation, the normalized mode has electric variance σ² = λ / (4χ sin θ), by the canonical normalization of the [free step](README.md#what-the-phase-measures). Multiplication by the command strength squared (2χJ)² gives the same coefficient as above. Thus the symmetric part N_t has **cos(tθ)** in place of sin(tθ). A different preparation can give exactly the same electric means and a different N.

## From a finite response to the fluctuations

No fitted frequencies enter the decoder. The calibrated Level 1 chart gives 1/8 < λ < 1 on the transverse space. To check this using rationals let H = CᵀC. Delete the last row and column after forming each of H A⁻¹ H/9 − H/8 and H − H A⁻¹ H/9, with A here the area matrix. All 26 pivots in each are strictly positive. The face columns sum to zero, so these are the required two comparisons on the entire image of C.

Set x = 2θ. Then sin x > 0 and cos² x ≤ ρ = (2(15/16)²−1)². For any positive n use

    Sₙ(x) = sin x Σ_{k=0}^{n−1} binom(2k,k) cos^{2k}(x)/4ᵏ
          = Σ_{j=0}^{n−1} aⱼ sin((2j+1)x).

The infinite binomial sum gives 1 after multiplication by sin x. The omitted terms are bounded by ρⁿ times that full sum since the binomial coefficients divided by 4ᵏ decrease. Expanding each power gives the nonnegative aⱼ in [the decoder](electric.py). Multiply by cos(tθ) and use the sine addition formula. This yields a direct prediction

    N̂_t = Σ aⱼ (R_{4j+2+t}+R_{4j+2−t})/2.

At each entry the truncation error is at most (2χJ²/√3)ρⁿ by orthonormality, Cauchy and λ/sin θ ≤ 2/√3. Error ε on each subtracted electric mean adds at most χ J ε Σ aⱼ. For ε = .001 and n = 16, the two terms total less than .000068. The response R itself has error at most .000028. These bounds assume exact calibration. They concern individual coefficients before any motion prediction.

| Last count used for lags 0–4 | Terms | Maximum observed difference in N against the coherent comparison |
|---:|---:|---:|
| 18 | 4 | .0000310 |
| 34 | 8 | .00000136 |
| 66 | 16 | 7.48 × 10⁻⁹ |
| 194 | 48 | 6.1 × 10⁻¹⁶ |

With 194 stops the resulting kernel, idle means and supplied exchange angle predict the [earlier 48 terminal probabilities](predict.json) of the proposed joint calculation within 5 × 10⁻¹⁵ on this replay. This comparison shares the same forward motion integrator. The [independent oscillator comparison](ACTION.md) has its own error. Small differences in the table report numerical agreement at ideal inputs. The causal response and the fitted geometry do not by themselves establish the fluctuation law.

## How to test the preparation

Take the owners of the 105 Level 1 seams. Each records a signed electric reading on a common preparation at a chosen stop, with exchanges disabled. Use fresh copies at 0, 1 and 2 on their aligned local counts. The comparisons require all the signed readings of one copy at the same stop, as in the [area experiment](../joint_field/AREA.md#a-detector-using-electric-records-alone). Hold the central directions fixed. Specify the intended displacement first and subtract its freely evolving electric mean **before squaring**. Subtracting the sample mean instead would hide an incorrect displacement. Resolve the 26 electric directions using the calibrated incidence and weights.

On one axis write c = cos θ, s = sin θ and v_t for the mean square divided by σ². With a the annihilation operator relative to the intended displacement, a normalized electric reading is

    X_t = a exp(−itθ) + a† exp(itθ).
    X₂ = 2c X₁ − X₀.

The only assumptions on the unknown preparation here are the regular finite oscillator representation and finite second moments. In particular the modes can be correlated. The [three-stop identity](Work.lean) gives

    ⟨a†a⟩ = [v₀ + (2−4c²)v₁ + v₂] / (8s²) − 1/2.

Expanding the squares cancels both terms containing ⟨a²⟩. No simultaneous reading of X₀ and X₁ enters the sum. Add the 26 nonnegative answers to obtain D. In the joint number basis every vector outside the target has at least one excitation. Thus the probability outside the target is at most D. At D = 0 the input on this sector must be precisely the specified displaced ground preparation. This conclusion uses the source bracket and free dynamics. It makes no claim that the primary repair selected that preparation.

For an initially independent word preparation the change in any later terminal probability under the same operation is at most √D. To see this, purify the input, project the field onto the target and normalize. The pure vectors have squared overlap at least 1−D. Their two-projector difference has nonzero eigenvalues of opposite signs and magnitude at most √D. Discarding the purifier or applying a common measurement cannot increase that difference. This bound applies to probabilities, with no corresponding claim for an unbounded field price.

For absolute error ε on each **unnormalized projected** second moment, use D ≤ D_est + 1.350 ε on this calibration. The factor is the summed absolute coefficient of all 78 terms. A measured D_est = 0 with ε = .00001 would bound the probability error by .00368. This is a required sensitivity on repeated copies. No shot count is inferred.

## Why two consecutive stops can fail

The ground preparation has normalized variances 1,1 and symmetrized correlation c at the first two stops. Reversing that correlation to −c preserves both variances. The new covariance is physical. In canonical quadratures with vacuum variances one, take X₀ = Q and X₁ = c Q + s P. Replace P by P−2c Q/s in the preparation. This shear preserves the bracket. The two complete electric distributions at individual stops agree, even with all seam readings, since the one changed mode is Gaussian and independent of the others. The third normalized variance becomes 1+8c². On the first mode it is 7.975321. Link A alone reads 6.330560 in place of 5.279100 for the third second moment. Thus three stops are minimal among consecutive, undriven electric acquisitions of this kind.

A single added quantum on mode 21 raises A's variance by only .00001822. A different control, one quantum on mode 13, changes the A fringe from .99188633 to .98959695 with identical mean responses. An equal mixture of zero and two quanta on that mode shares the one-quantum second moments and gives .98959827. These factors follow by expanding a displacement in the first three number states. The [tests](test_electric.py) also exponentiate the quadrature directly. Away from the minimum, second moments alone cannot determine all fringes.

## Is the motion difference large enough?

Compare two physical minimum-input field kernels with the same exchange, charge settings and aligned duration. Suppose each sharp response through count 66 and each idle mean on the two contacts differ by at most .001 **between the two candidates**. If both are estimated from a common reading with absolute error η, allow 2η here. Both use the eigenvalue band above. The n = 16 approximation gives the following bounds on differences

    δN ≤ 2 × truncation + noise < .000081,
    δR ≤ χ J × .001,       δμ ≤ 2χ J × .001.

The two truncation terms cover both endpoints. No assumption that a noisy empirical matrix is a physical kernel is needed.

For the [four-contact motion test](ACTION.md#eliminating-the-field-without-discarding-its-response) the change of a terminal matter probability is bounded by

    16 δN + 24 δR + 4 δμ.

To verify this, interpolate the two Gram matrices linearly. A physical implementation at every intermediate point uses independent vacuum fields with the two amplitudes multiplied by √t and √(1−t). Interpolate the means separately. Differentiate the exact two-history exponent. The hopping expansion on four intervals converges absolutely because the hopping is bounded, the diagonal propagators are unitary and all occupation times are at most one. Thus differentiation inserts the indicated factors under the path integrals.

Each difference of forward and backward occupation times inserts the commutator with a word projector P integrated over its unit interval. A sum inserts the anticommutator. This follows by multiplying a path by its occupation indicator on the chosen side at that time. Multiple insertions are time ordered, with both orders included for points in the same interval. Between insertions the full joint propagation preserves trace norm. The commutator costs at most one in trace norm by replacing P with P−I/2. The anticommutator costs at most two. The last insertion is a commutator, so the final term has trace zero. A measurement effect M can therefore be replaced by M−I/2 at cost at most one half.

There are eight displacement indicators, two for each of four visits. The fluctuation term has 8² pairs, coefficient one half, two commutators and the final factor one half. The causal term uses only 6 × 4 strictly ordered pairs of visits and channels because the commands within a visit commute. Its anticommutator comes first. The mean term has eight single insertions. This gives the bound throughout the interpolation, including its integral.

For the independently prepared equal mixture with two vacancies, start from the [computed probability](../joint_field/README.md) .32426156. The change from the response and means is at most .002184. Allow D ≤ .0000135 for the actual preparation, contributing at most .003675. The [occupation cutoff allowance](../joint_field/ACTION.md#error-from-the-occupation-cutoff) is .00000282. The resulting upper prediction is below **.33013**, leaving more than .00320 to the one-third prediction of every preset reversible drive independent of the input address. For that control the equally weighted three starting columns give the squared row norm divided by three. Even a further .001 absolute error on each terminal estimate leaves the ranges disjoint.

This is a conditional sensitivity calculation with the exchange angle and χ fixed, excluding any other apparatus or numerical error. It concerns the proposed joint extension. The electric controls cannot supply the unaccounted work [at its first contact](ACTION.md#can-the-local-comparison-detect-the-energy-problem).

## If only one receiver is available

Holders 10 and 13 can instead record just B, at a cost in duration and precision. The [earlier calibration](../joint_field/LINES.md) gives distinct positive angles below π/2 and nonzero weights on B. For each pair j ≤ k choose δ = θⱼ+θₖ and m = floor(π/δ). Form the polynomial

    b(z) = sin δ − sin((m+1)δ) zᵐ + sin(mδ) z^(m+1).

Its coefficients are nonnegative and b(exp(iδ)) = 0. Multiply all 351 factors after normalizing each by b(1), then convolve the coefficients with a uniform average over T consecutive counts. Use the resulting positive weights p_t on the second moments about the prescribed reference. This removes every pair term even for nonstationary inputs.

Let f_t have components u_Bj σⱼ exp(itθⱼ). The remaining excess above the vacuum variance is twice the weighted mean occupation of these linear combinations. Its coefficient matrix is the Gram matrix of the rows √p_t f_t. For T ≥ 26 each translated uniform window has full column rank by the Vandermonde determinant. The average therefore has positive smallest eigenvalue γ. The excess is at least 2γD. Equality to zero again certifies the input.

The exact construction with T = 26 ends at count 878 on these angles. Taking T = 1024 ends at 1876 with a numerical γ of .001525. This last conditioning estimate uses the source frequencies at floating precision. An uncertainty in the angles can leave uncancelled pair terms. Use the three-stop test where all seam readings are available.

## Replay

From RER with the sibling Collider installation and mounted source, run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.influence
for r in electric floor; do
  .venv/bin/python -B -W error -m "$m.$r" --mounted
done
.venv/bin/python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true --pyargs "$m.test_electric"
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/openwave/influence/Work.lean)
~~~

The Lean file checks the finite trigonometric polynomial identity after introducing c and s and the two-stop contrast. The oscillator assumptions, rank and error analysis above have separate justifications.
