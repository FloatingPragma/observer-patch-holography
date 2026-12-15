# Can clock order alone rule out a colour ruler?

**Yes.** Observer 291 compares letters with 481 and 483 at four choices of local record. The two pairs give opposite answers about whether staggering their reports increases the inferred range. Future-directed clocks require one common inequality for spacelike lengths in a normal region of constant curvature. Neither choice of monotonic sign works, even allowing a different nonlinear response for each pair.

[Checks](test_order_ruler.py) · [First calibration](interval_ruler.md) · [Held events](held_ruler.md) · [Source](../row_26/survey_kernel.md)

## 2a · Four choices of records

Use the same Level 4 survey reference on 288–291–290–481–483–480, numbered 0…5. These are calculated follow-ups to `20261203-electric-seams-v1`, seed 2026120113, [manifest and comparison data](interval_ruler.json). Keep the charges, exterior and pooled common rotations. Release before B on 01,23,45. A serves 12,34. Early means the continuing record after B, late the next record after A on that holder's clock.

On each fresh copy choose one common colour basis uniformly among the four mutually unbiased bases. Read **1** early or late. Independently choose whether **both 3 and 4** answer early or late. Keep all answers. Both A turns occur. The early test on one contact commutes with every operation on the other. A late measurement pulled back through its turn and an early measurement on the other contact therefore give exactly the same joint probabilities as applying just the turns whose answers come late. The test directly uses the early projectors, both turns and the late projectors on the 81 interior words. No estimate asks a holder for two undisturbed answers on one copy.

Report p = 1 − 2 Pr(same letter). The indices u,v give the early (0) or late (1) choices on the two contacts.

| Pair | 00 | 10 | 01 | 11 |
|---|---:|---:|---:|---:|
| 291 with 481 | .22614975 | .27795169 | .27795169 | .22614975 |
| 291 with 483 | .47252941 | .42072747 | .42072747 | .47252941 |

On either row every mixed-to-matched difference has magnitude above .0518019. Each comparison uses two raw match probabilities, so absolute error **.01295 per raw probability** preserves all four strict orderings on each row. This is a sufficient error budget, without a claim of achieved sampling precision.

**Why the rows disagree.** In a common basis the sum of the two match tests commutes with exchanging 3 and 4. For any input and either left choice, moving the right reports therefore preserves their sum. This excludes even a common positive affine assignment to spacelike **length** when both pairs must give strict clock inequalities. For this reference the direction of the separate changes also excludes monotone nonlinear assignments below. The [186 rotations](../row_26/ordered_reference.md) integrate the common colour average on each retained pair since the selected turns preserve each inventory. The entire two-letter density for those measurements is p P₋/3 + (1−p) P₊/6 for the odd and even projectors. Testing another basis on the same pair adds no independent calibration when the rotation label is discarded. Retaining three-letter correlations is a different experiment.

## 2b · A necessary inequality for future clocks

Take two future causal segments X(u), Y(v) with the named records as endpoints. Assume a single time orientation and a smooth family of unique spacelike geodesic connectors throughout their parameter rectangle, in a common normal region of constant sectional curvature K. Use the direct branch, before a conjugate point. The sign convention is positive for spacelike squared length. Neither equal clock rates nor a common time origin is required.

Let r be connector length and e its unit initial tangent. The first variation gives ∂ᵤr = −⟨X′,e⟩. Move Y with X fixed. The transverse Jacobi field along the connector starts at zero, has initial derivative ∂ᵥe, and ends at the component of Y′ perpendicular to the final tangent. In a parallel frame it solves J″ + KJ = 0, so

    ∂ᵤ∂ᵥ r = −⟨X′⊥, parallel transport of Y′⊥ back to X⟩ / S_K(r),

where S_K(r) is sin(√K r)/√K for K>0, r for K=0 and sinh(√(−K) r)/√(−K) for K<0. It is positive on the stated branch. Removing the component along a spacelike unit vector leaves a future causal vector, as seen in a frame where that vector lies along a spatial axis. Parallel transport preserves the chosen future cone. Thus the derivative is nonnegative. It is strictly positive for nonzero velocities if one is timelike. Integrating gives

    r00 + r11 ≥ r10 + r01.

For example two stationary clocks five units apart advancing three units in flat spacetime give 10 ≥ 8. Reversing just one clock reverses the sign. The argument also works if the inverse transverse Jacobi map takes the future cone into the future cone in some other geometry. General variable curvature need not provide this property.

A strictly increasing function of p as spacelike length violates the inequality for 291 with 481. A strictly decreasing one violates it for 291 with 483. Only a common direction of strict monotonicity on these ranges is required. Every pair may choose its own scale and offset. The result also tests positive squared lengths, since taking the square root preserves order.

**Wait control.** If continuing waits also represent positive proper time, 288 and 480 give a simpler exact test. Both wait through A. All four pair readings are identical for any input because the two turns act entirely on the other four holders. Any single-valued conversion of that pair's colour reading alone gives equality, whereas the two timelike legs require strict inequality. This exact control has no finite noise margin for arbitrary response functions. Zero elapsed waits or parallel null motion would remove the strict test.

**Scope.** The four event choices must refer to the same undisturbed observer histories across copies. The order of reports alone supplies neither physical lengths nor the normal-region hypothesis. In particular, negative curvature here uses one normal chart for the entire rectangle, with no wrapping or choice among long geodesics. The result leaves open a ruler using timing and signal history, a statistic confined to one generation, opposite signs on different pairs and more general spacetime geometries. It gives no failure of causal succession in the underlying records.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_order_ruler"
~~~
