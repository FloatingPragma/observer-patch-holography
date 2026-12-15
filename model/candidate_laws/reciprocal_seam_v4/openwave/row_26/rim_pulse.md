# A compact wave crossing the rim

**At one cut the wide pulse gives entropy slope .100293 and stress contribution .020772. The scalar term on the rim accounts for .079522.** Adding the Wald correction with the coefficient from the [shared action](shared_metric.md) removes the difference on all 16 cuts. This tests the matter and boundary terms. It leaves the physical area response to be established independently.

[Preparations](compact_current.md) · [Regional entropy proof](current_ball.md) · [Calculation](rim_pulse.py) · [Receipt](rim_pulse.json) · [Independent checks](test_rim_pulse.py)

## 2a · Three readings on one region

Use the two [untagged pulses](compact_current.py) centred at m★=1/2. Average over the displacement signs, retain every trial and differentiate in the squared amplitude at zero from above vacuum. C compares the central clock interval. D compares the local improved stress across the static slice and the excess field variance on the rim. These are expectations in the prepared scalar field limit, with the calibrated field and clock modes supplied.

Use de Sitter length one, q(x)=√(1−x²), static slice m q(x)=m₀, and areal radius a. The flat clock interval has centre M=m₀/q(a), half-length S=aM and offset d=M−m★. For the central profile h and wave w of the compact pulse the three readings are

    Y = π²/S ∫[d−S,d+S] [S²−(v−d)²] h(v)² dv,
    B = 2π ∫₀ᵃ [q(x)−q(a)]/a · δTₙₙ · 4πx² dx/q(x),
    U = ∮ δ⟨Φ²⟩ dArea = 4πa² M² w(d,S)².

The clock formula remains valid when the source crosses the rim. In the [coherent entropy integral](current_ball.md#two-independent-routes-to-the-derivative) on the flat section put u=rw. Then r²(wₜ²+wᵣ²)=uₜ²+uᵣ²−∂ᵣ(u²/r). Against (S²−r²)/2 the last term integrates to −∫u², cancelling the explicit bulk scalar term. The remaining sum of squares is [h(d+r)²+h(d−r)²]/2. The endpoint integration uses the vanishing weight at S, without requiring w(d,S)=0.

For B the code propagates the wave at each x to m=m₀/q(x), r=mx. The normal reads m⁴(T₀₀+2xT₀ᵣ+x²Tᵣᵣ)/q(x)² from the flat improved stress. For both B and U subtract the vacuum comparison of smeared fields before taking the coincidence limit. The difference is smooth. The field gain M cancels the change in the rim measure, since aM=S.

## 2b · Independent boundary control

For the scalar action with curvature term −Φ² Scal/12 the Wald contribution is −πU/3. The test compares **Y−πU/3** with B. No area or stress coefficient is adjusted to the profiles.

| Width | m₀ | a | Y | B | Wald |
|---|---:|---:|---:|---:|---:|
| Wide | .504 | 1/128 | .100293 | .020772 | −.079522 |
| Narrow | .504 | 1/128 | .306411 | .172505 | −.133906 |
| Wide | .496 | 1/64 | .309003 | .227330 | −.081673 |
| Narrow | .496 | 1/64 | .813973 | .804003 | −.009970 |

The saved calculation covers both epochs and widths at a=1/128, 1/64, 1/32 and 1/16. The largest absolute corrected residual is below 10⁻¹³ in this quadrature. A direct flat Cauchy integral checks the two smallest radii. Reversing the boundary sign leaves a discrepancy above .018 on each. At 1/16 both waves clear the rim. Choosing M=m★ instead makes the field vanish exactly on a smaller rim with nonzero velocity variance there. These numerical checks do not bound physical detector errors.

The cancellation uses the specified coupling, vacuum subtraction and edge convention once each. It does not measure the remaining term η δArea at fixed proper volume. That step needs the [independent geometric premises](shared_metric.md) on the same cuts.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.rim_pulse` from the repository root.
