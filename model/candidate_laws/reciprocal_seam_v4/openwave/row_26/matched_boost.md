# Can observers cancel the unknown stress coefficient by their choice of velocity?

**Two appropriately moving observers give a nonzero source contrast independent of the unknown curvature coefficient.** On the [harmonic preparation](harmonic_stress.md) the calibrated value is .01342770638 in the first pair of frames. One action gives a zero difference at equal speeds but gives the same nonzero answer as the others here.

[Reconstructed entries and conditional predictions](matched_boost.json) · [Calculation](matched_boost.py) · [Independent tests](test_matched_boost.py) · [Finite algebra in Lean](MatchedBoost.lean) · [Finite regions](rim_free.md)

## 2a · Use the same field in both frames

Use the field-0 signs and measured trigger coefficients of [group 4077605815](harmonic_stress.json). Keep every displacement sign and profile hidden in the untagged comparison. The two arms use the common overall sign on each whole profile. The local difference U=A³(1+x²−y²) in squared field is harmonic. On this domain with the same subtraction and canonical kinetic term, any finite number of powers of □ on scalar curvature in the potential therefore leave just one disputed coefficient c=∂F/∂R−1/6.

In the stated tetrad at the central event let a=A★=.51380001627. The difference in energy density and two perpendicular pressures from the reconstructed profiles is

    ρ=−12a³c,       pₓ=−a⁵/3−2a⁵c,       pᵧ=−pₓ.

The flux vanishes at the centre. Use matched observers X and Y moving along their respective axes. For each let sᵢ=(γᵢvᵢ)² in units with light speed one. Its normal source is Tᵢ=(1+sᵢ)ρ+sᵢpᵢ. Set sₓ=s(1−b/6), sᵧ=s(1+b/6). Then

    Tᵧ−Tₓ = 2s a⁵/3 + 4s a³ c(a²−b).

The unique b eliminating c for every value is **b=a²**. This uses the measured reference gain in the assumed chart. The [Lean calculation](MatchedBoost.lean) checks the cancellation and its uniqueness in this family. Finite sign reconstructions at 160 and 320 sweeps per delay unit give the same results within 10⁻¹¹ for c=−1/6, 0, 1/12. These are stress predictions on the prepared field. A physical velocity or pressure calibration still requires independent measurements.

| s | vₓ | vᵧ | Tᵧ−Tₓ | Predicted diamond difference per κ |
|---:|---:|---:|---:|---:|
| 9/16 | .591354 | .608259 | .01342771 | .000447590 |
| 1 | .699109 | .714677 | .02387148 | .000795716 |

## 2b · What clocks and surveys would have to show

Have X and Y identify the same central event and compare [short causal intervals](diamond_frames.md) with endpoints on their own calibrated geodesic clocks. Use the coefficient Hᵢ of τ² in the fractional four-volume variation at fixed proper duration τ. If the metric has the same Einstein response κ to this source then Hᵢ=κ(Tᵢ/30+tr T/45). Thus

    Hᵧ−Hₓ = κ s a⁵/45.

The trace and any common additive offset cancel. The second pair must see **16/9** as much difference. Independently each [small spatial ball](cap_curvature.md) of reference radius r at fixed proper volume would give δArea/r⁴ → −4πκTᵢ/15. The difference of these area coefficients is −8π times the diamond difference. That last relation follows from geometry alone and cannot establish a material source. A common field response would predict both from the recorded profiles.

**Calibration control.** For a common s with no matching, c=−1/6 hides the effect entirely. Include the resting observer O to rescue the comparison. For equal-speed measurements X,Y let M=(Hₓ+Hᵧ)/2−Hₒ. Then

    Hᵧ−Hₓ+(b/3) M

equals the unequal-speed forecast, including the residual proportional to a²−b. If each estimate has absolute error E and the supplied value b differs from a² by at most u, the error budget relative to ideal matching is (2+b/3)E + u(|M_measured|+2E)/3 for 0≤b<6. This uses the observed mean and requires no prior bound on c. Include velocity, clock, finite-radius and population errors in E. Also propagate a's error in the target a⁵. Exact matching of just two readings costs at most their summed errors.

In the receipt, `expected_entropy` denotes the coefficient of r⁴ from the weighted conformal source. At b=a² the rim difference also cancels to this order. In the [finite cap formula](tilted_cap.md), the leading rim integrals agree at order r². Their next difference is 4πa³r⁴·2s(b−a²)/3. At nonzero radius the full integrals matter.

The [finite tilted caps](tilted_cap.md) give a distinct comparison at nonzero radius. Suppressing a bulk ambiguity alone can leave a surface contribution. The [three-frame calculation](rim_free.md) removes both, and the [null profile](null_beam.md) avoids them throughout a region. None of these calculations identifies the proper volume with a count of appointments, determines κ or demonstrates an independent area response.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.matched_boost` from the repository root.
