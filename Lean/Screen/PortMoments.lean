import Screen.SeamCurrentEdge30Moment
import Screen.A5PrimitivePortPrediction
import Mathlib.Util.AssertNoSorry

open scoped BigOperators goldenRatio

/-!
# The port sums of a cell and the coefficients of the hop between ports

WHAT IS READ.  The twelve port vectors `portVector p` of `Screen.SeamCurrentEdge30Moment`, the
corners `(0, ±1, ±φ)`, `(±1, ±φ, 0)`, `(±φ, 0, ±1)` of the icosahedron, each of squared length
`φ + 2`; the unit port directions `unitPort p = portVector p / √(φ + 2)`; the dot product `dot`, the
squared length `radiusSquared k = dot k k`, and the polynomial `I6` of that module, the spin-six
invariant normalized by `I6_vertex_normalization` to `I6 v = |v|^6` at every port vector, so that
`I6` is one on every unit port direction.  `I6` is homogeneous of degree six (`I6_smul`), so on a
wave vector `k n` with `|n| = 1` it is `k^6 I6 n`.  The flagship defines
`I_6(n) = (25/132) ∑_i P_6(u_i·n)`, also one along a port; that it agrees with `I6 n` on unit
directions is not proved here.

WHAT IS ASSUMED.  Nothing beyond these definitions.  The hop between ports is the symbol
`ω² = (1/(2a²)) ∑_i (1 - cos(a k u_i·n))` of Theorem `thm:spin-six` (b) of the flagship paper.
**The Taylor step.**  The coefficients `C4`, `B0`, `B6` are defined as the coefficients of `a² k⁴`,
`a⁴ k⁶` and `a⁴ k⁶ I6` after each `1 - cos x` is replaced by its Taylor polynomial of degree six,
`x²/2 - x⁴/24 + x⁶/720` (`oneSubCosT6`).  The remainder `O(a⁶ k⁸)` of the flagship's equation is not
proved here.

WHAT IS PROVED.
* `portSum2`, `portSum4`, `portSum6` (the port sums of the proof of `thm:spin-six` (b)): for the
  twelve unit port directions, `∑ (u_i·k)² = 4 |k|²`, `∑ (u_i·k)⁴ = (12/5) |k|⁴` and
  `∑ (u_i·k)⁶ = (12/7) |k|⁶ + (64/175) I6 k`.  The raw forms for the port vectors of length
  `√(φ + 2)` are `portVectorSum2`, `portVectorSum4`, `portVectorSum6`.
* `portSum6_at_port`: at a port direction the sixth sum is `2 + 10 · 5⁻³ = 2.08`, the value that
  fixes the multiple `64/175` in the flagship's proof.
* `port_coefficients`: `C4 = (1/2)(-1/24)(12/5) = -1/20`, `B0 = (1/2)(1/720)(12/7) = 1/840`,
  `B6 = (1/2)(1/720)(64/175) = 2/7875`: the constants of `Screen.A5PrimitivePortPrediction` are the
  Taylor coefficients of `1 - cos` times the port sums, with the weight `1/2` of the symbol.
* `portSymbolT6_eq`: the port symbol with every cosine cut after its sixth-power term is exactly
  `|k|² + C4 a² |k|⁴ + a⁴ (B0 |k|⁶ + B6 I6 k)` for every step `a ≠ 0`: the terms up to `k⁶` of the
  flagship's equation `eq:port-dispersion`, with the library's `I6` in place of `I_6`.
* `seamSymbolT6_eq`: the same for the hop along the thirty seams,
  `(1/(5a²)) ∑_j (1 - cos(a k w_j·n))` with the unit seam directions `w_j`: the same `C4` and `B0`,
  and `seamLambdaB6 = -1/12600` in place of `B6`, so `B6/B0 = -1/15`
  (`SeamCurrentEdge30Moment.seam_edge30_ray`).

No port or seam is declared a physical hop here, and no clock or length scale is supplied.
-/

namespace OPH.PortMoments

open OPH.SeamCurrentEdge30Moment

/-- The dot product of three real coordinates. -/
local notation "dot" => OPH.PrimitivePortTranslationBridge.dot

/-- `√5² = 5`. -/
private theorem sqrt5_sq : Real.sqrt 5 ^ 2 = (5 : ℝ) := by
  norm_num

/-- `√5³ = 5 √5`. -/
private theorem sqrt5_cube : Real.sqrt 5 ^ 3 = 5 * Real.sqrt 5 := by
  calc
    Real.sqrt 5 ^ 3 = Real.sqrt 5 * Real.sqrt 5 ^ 2 := by ring
    _ = 5 * Real.sqrt 5 := by rw [sqrt5_sq]; ring

/-- `√5⁴ = 25`. -/
private theorem sqrt5_four : Real.sqrt 5 ^ 4 = (25 : ℝ) := by
  calc
    Real.sqrt 5 ^ 4 = (Real.sqrt 5 ^ 2) ^ 2 := by ring
    _ = 25 := by rw [sqrt5_sq]; norm_num

/-- `√5⁵ = 25 √5`. -/
private theorem sqrt5_five : Real.sqrt 5 ^ 5 = 25 * Real.sqrt 5 := by
  calc
    Real.sqrt 5 ^ 5 = Real.sqrt 5 * Real.sqrt 5 ^ 4 := by ring
    _ = 25 * Real.sqrt 5 := by rw [sqrt5_four]; ring

/-- `√5⁶ = 125`. -/
private theorem sqrt5_six : Real.sqrt 5 ^ 6 = (125 : ℝ) := by
  calc
    Real.sqrt 5 ^ 6 = (Real.sqrt 5 ^ 2) ^ 3 := by ring
    _ = 125 := by rw [sqrt5_sq]; norm_num

/-- The squared length of a port vector is `φ + 2`. -/
theorem portVector_sq (p : Fin 12) : radiusSquared (portVector p) = φ + 2 := by
  fin_cases p <;>
    simp [radiusSquared, portVector, OPH.PrimitivePortTranslationBridge.dot,
      Fin.sum_univ_succ] <;>
    ring_nf <;>
    simp only [sqrt5_sq] <;>
    ring

/-- `φ + 2` is positive. -/
theorem phi_add_two_pos : 0 < φ + 2 := by
  have := Real.goldenRatio_pos
  linarith

/-! ## The raw sums over the twelve port vectors -/

set_option maxHeartbeats 4000000 in
/-- The second sum over the port vectors: `∑ (p·k)² = 4 (φ + 2) |k|²`. -/
theorem portVectorSum2 (k : Vec3) :
    ∑ p : Fin 12, dot (portVector p) k ^ 2 = 4 * (φ + 2) * radiusSquared k := by
  simp [radiusSquared, portVector, OPH.PrimitivePortTranslationBridge.dot, Fin.sum_univ_succ]
  ring_nf
  simp only [sqrt5_sq]
  ring

set_option maxHeartbeats 8000000 in
/-- The fourth sum over the port vectors: `∑ (p·k)⁴ = (12/5) (φ + 2)² |k|⁴`. -/
theorem portVectorSum4 (k : Vec3) :
    ∑ p : Fin 12, dot (portVector p) k ^ 4 = 12 / 5 * (φ + 2) ^ 2 * radiusSquared k ^ 2 := by
  simp [radiusSquared, portVector, OPH.PrimitivePortTranslationBridge.dot, Fin.sum_univ_succ]
  ring_nf
  simp only [sqrt5_four, sqrt5_cube, sqrt5_sq]
  ring

set_option maxHeartbeats 16000000 in
/-- The sixth sum over the port vectors: `∑ (p·k)⁶ = (φ + 2)³ ((12/7) |k|⁶ + (64/175) I6 k)`. -/
theorem portVectorSum6 (k : Vec3) :
    ∑ p : Fin 12, dot (portVector p) k ^ 6
      = (φ + 2) ^ 3 * (12 / 7 * radiusSquared k ^ 3 + 64 / 175 * I6 k) := by
  simp [radiusSquared, I6, portVector, OPH.PrimitivePortTranslationBridge.dot, Fin.sum_univ_succ]
  ring_nf
  simp only [sqrt5_six, sqrt5_five, sqrt5_four, sqrt5_cube, sqrt5_sq]
  ring

/-! ## The unit port directions -/

/-- The length `√(φ + 2)` of every port vector. -/
noncomputable def portLength : ℝ := Real.sqrt (φ + 2)

/-- The square of the port length is `φ + 2`. -/
theorem portLength_sq : portLength ^ 2 = φ + 2 :=
  Real.sq_sqrt phi_add_two_pos.le

/-- The port length is positive. -/
theorem portLength_pos : 0 < portLength :=
  Real.sqrt_pos.mpr phi_add_two_pos

/-- The unit vector through the corner of port `p`. -/
noncomputable def unitPort (p : Fin 12) : Vec3 := portLength⁻¹ • portVector p

/-- The dot product with a unit port direction is the dot product with the port vector divided by
the port length. -/
theorem dot_unitPort (p : Fin 12) (k : Vec3) :
    dot (unitPort p) k = dot (portVector p) k / portLength := by
  unfold unitPort OPH.PrimitivePortTranslationBridge.dot
  rw [div_eq_inv_mul, Finset.mul_sum]
  refine Finset.sum_congr rfl (fun d _ => ?_)
  simp only [Pi.smul_apply, smul_eq_mul]
  ring

/-- An even power of a dot product with a unit port direction. -/
theorem dot_unitPort_pow (p : Fin 12) (k : Vec3) (m : ℕ) :
    dot (unitPort p) k ^ (2 * m) = dot (portVector p) k ^ (2 * m) / (φ + 2) ^ m := by
  rw [dot_unitPort, div_pow, pow_mul portLength, portLength_sq]

/-- The unit port directions have length one. -/
theorem unitPort_sq (p : Fin 12) : radiusSquared (unitPort p) = 1 := by
  have h1 : radiusSquared (unitPort p) = portLength⁻¹ ^ 2 * radiusSquared (portVector p) := by
    unfold radiusSquared unitPort OPH.PrimitivePortTranslationBridge.dot
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl (fun d _ => ?_)
    simp only [Pi.smul_apply, smul_eq_mul]
    ring
  rw [h1, portVector_sq, inv_pow, portLength_sq]
  exact inv_mul_cancel₀ phi_add_two_pos.ne'

/-! ## The port sums -/

/-- **The second port sum.**  For the twelve unit port directions, `∑ (u_i·k)² = 4 |k|²`. -/
theorem portSum2 (k : Vec3) : ∑ p : Fin 12, dot (unitPort p) k ^ 2 = 4 * radiusSquared k := by
  have e : ∀ p, dot (unitPort p) k ^ 2 = dot (portVector p) k ^ 2 / (φ + 2) := fun p => by
    simpa using dot_unitPort_pow p k 1
  simp only [e]
  rw [← Finset.sum_div, portVectorSum2]
  field_simp [phi_add_two_pos.ne']

/-- **The fourth port sum.**  For the twelve unit port directions, `∑ (u_i·k)⁴ = (12/5) |k|⁴`. -/
theorem portSum4 (k : Vec3) :
    ∑ p : Fin 12, dot (unitPort p) k ^ 4 = 12 / 5 * radiusSquared k ^ 2 := by
  have e : ∀ p, dot (unitPort p) k ^ 4 = dot (portVector p) k ^ 4 / (φ + 2) ^ 2 := fun p => by
    simpa using dot_unitPort_pow p k 2
  simp only [e]
  rw [← Finset.sum_div, portVectorSum4]
  field_simp [phi_add_two_pos.ne']

/-- **The sixth port sum.**  For the twelve unit port directions,
`∑ (u_i·k)⁶ = (12/7) |k|⁶ + (64/175) I6 k`. -/
theorem portSum6 (k : Vec3) :
    ∑ p : Fin 12, dot (unitPort p) k ^ 6 = 12 / 7 * radiusSquared k ^ 3 + 64 / 175 * I6 k := by
  have e : ∀ p, dot (unitPort p) k ^ 6 = dot (portVector p) k ^ 6 / (φ + 2) ^ 3 := fun p => by
    simpa using dot_unitPort_pow p k 3
  simp only [e]
  rw [← Finset.sum_div, portVectorSum6]
  field_simp [phi_add_two_pos.ne']

/-- `I6` is homogeneous of degree six. -/
theorem I6_smul (c : ℝ) (k : Vec3) : I6 (c • k) = c ^ 6 * I6 k := by
  simp only [I6, Pi.smul_apply, smul_eq_mul]
  ring

/-- `I6` is one on every unit port direction. -/
theorem I6_unitPort (p : Fin 12) : I6 (unitPort p) = 1 := by
  unfold unitPort
  rw [I6_smul, I6_vertex_normalization, portVector_sq, inv_pow, ← portLength_sq, ← pow_mul]
  have hL := portLength_pos.ne'
  field_simp

/-- **The value at a port.**  At a port direction the sixth port sum is `2 + 10 · 5⁻³ = 2.08`: the
port itself and its antipode give `1` each and the ten others `5⁻³` each.  This value fixes the
multiple `64/175` of `I6`, since `12/7 + 64/175 = 2.08`. -/
theorem portSum6_at_port (p : Fin 12) :
    ∑ q : Fin 12, dot (unitPort q) (unitPort p) ^ 6 = 2 + 10 * (5 : ℝ)⁻¹ ^ 3 := by
  rw [portSum6, unitPort_sq, I6_unitPort]
  norm_num

/-! ## The Taylor step and the coefficients -/

/-- The Taylor polynomial of `1 - cos x` up to the sixth power: `x²/2 - x⁴/24 + x⁶/720`. -/
noncomputable def oneSubCosT6 (x : ℝ) : ℝ := x ^ 2 / 2 - x ^ 4 / 24 + x ^ 6 / 720

/-- **The coefficients from the Taylor step.**  With the weight `1/2` of the port symbol, the Taylor
coefficients `1/2`, `-1/24` and `1/720` of `1 - cos` and the port sums `4`, `12/5` and
`12/7 + (64/175) I6`: the coefficient of `k²` is one, and `C4`, `B0` and `B6` of
`Screen.A5PrimitivePortPrediction` are the products for `k⁴`, `k⁶` and `k⁶ I6`. -/
theorem port_coefficients :
    (1 / 2 : ℚ) * (1 / 2) * 4 = 1
      ∧ OPH.A5PrimitivePortPrediction.C4 = (1 / 2 : ℚ) * (-1 / 24) * (12 / 5)
      ∧ OPH.A5PrimitivePortPrediction.B0 = (1 / 2 : ℚ) * (1 / 720) * (12 / 7)
      ∧ OPH.A5PrimitivePortPrediction.B6 = (1 / 2 : ℚ) * (1 / 720) * (64 / 175) := by
  refine ⟨by norm_num, ?_, ?_, ?_⟩ <;>
    norm_num [OPH.A5PrimitivePortPrediction.C4, OPH.A5PrimitivePortPrediction.B0,
      OPH.A5PrimitivePortPrediction.B6]

/-- The port symbol with every cosine cut after its sixth-power term:
`(1/(2a²)) ∑_i T₆(a (u_i·k))`, with `T₆(x) = x²/2 - x⁴/24 + x⁶/720`. -/
noncomputable def portSymbolT6 (a : ℝ) (k : Vec3) : ℝ :=
  (2 * a ^ 2)⁻¹ * ∑ p : Fin 12, oneSubCosT6 (a * dot (unitPort p) k)

/-- **The polynomial part of the port dispersion.**  For every step `a ≠ 0`, the port symbol with
every cosine cut after its sixth-power term is
`|k|² + C4 a² |k|⁴ + a⁴ (B0 |k|⁶ + B6 I6 k)`, with `C4 = -1/20`, `B0 = 1/840`, `B6 = 2/7875`.  On
the wave vector `k n` with `|n| = 1` this is `k² - (a²/20) k⁴ + (a⁴/840)(1 + (16/75) I6 n) k⁶`. -/
theorem portSymbolT6_eq (a : ℝ) (ha : a ≠ 0) (k : Vec3) :
    portSymbolT6 a k
      = radiusSquared k + (OPH.A5PrimitivePortPrediction.C4 : ℝ) * a ^ 2 * radiusSquared k ^ 2
        + a ^ 4 * ((OPH.A5PrimitivePortPrediction.B0 : ℝ) * radiusSquared k ^ 3
          + (OPH.A5PrimitivePortPrediction.B6 : ℝ) * I6 k) := by
  have e : ∀ p, oneSubCosT6 (a * dot (unitPort p) k)
      = a ^ 2 / 2 * dot (unitPort p) k ^ 2 - a ^ 4 / 24 * dot (unitPort p) k ^ 4
        + a ^ 6 / 720 * dot (unitPort p) k ^ 6 := fun p => by
    unfold oneSubCosT6
    ring
  unfold portSymbolT6
  simp only [e, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
  rw [portSum2, portSum4, portSum6]
  norm_num [OPH.A5PrimitivePortPrediction.C4, OPH.A5PrimitivePortPrediction.B0,
    OPH.A5PrimitivePortPrediction.B6]
  field_simp
  ring

/-- The seam symbol with every cosine cut after its sixth-power term:
`(1/(5a²)) ∑_j T₆(a (w_j·k))`, with the unit seam directions `w_j = d_j/2` of the thirty seam
differences `d_j` of length two. -/
noncomputable def seamSymbolT6 (a : ℝ) (k : Vec3) : ℝ :=
  (5 * a ^ 2)⁻¹ * ∑ e : Fin 30, oneSubCosT6 (a * (dot (carrierSeamDifference e) k / 2))

/-- **The polynomial part of the seam dispersion.**  For every step `a ≠ 0`, the seam symbol with
every cosine cut after its sixth-power term is `|k|² + C4 a² |k|⁴ + a⁴ (B0 |k|⁶ + B6' I6 k)` with
the same `C4` and `B0` as the ports and `B6' = seamLambdaB6 = -1/12600`. -/
theorem seamSymbolT6_eq (a : ℝ) (ha : a ≠ 0) (k : Vec3) :
    seamSymbolT6 a k
      = radiusSquared k + (OPH.A5PrimitivePortPrediction.C4 : ℝ) * a ^ 2 * radiusSquared k ^ 2
        + a ^ 4 * ((OPH.A5PrimitivePortPrediction.B0 : ℝ) * radiusSquared k ^ 3
          + (seamLambdaB6 : ℝ) * I6 k) := by
  have e : ∀ j, oneSubCosT6 (a * (dot (carrierSeamDifference j) k / 2))
      = a ^ 2 / 2 * (dot (carrierSeamDifference j) k ^ 2 / 4)
        - a ^ 4 / 24 * (dot (carrierSeamDifference j) k ^ 4 / 16)
        + a ^ 6 / 720 * (dot (carrierSeamDifference j) k ^ 6 / 64) := fun j => by
    unfold oneSubCosT6
    ring
  have m2 := seamMoment2_eq k
  have m4 := seamMoment4_eq k
  have m6 := seamMoment6_eq k
  unfold seamMoment2 at m2
  unfold seamMoment4 at m4
  unfold seamMoment6 at m6
  unfold seamSymbolT6
  simp only [e, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
  rw [m2, m4, m6]
  norm_num [OPH.A5PrimitivePortPrediction.C4, OPH.A5PrimitivePortPrediction.B0, seamLambdaB6,
    edge30Weight]
  field_simp
  ring

/-- The anisotropic seam coefficient is `-1/12600`. -/
theorem seamLambdaB6_val : seamLambdaB6 = -1 / 12600 := by
  norm_num [seamLambdaB6, edge30Weight]

end OPH.PortMoments

assert_no_sorry OPH.PortMoments.portVectorSum2
assert_no_sorry OPH.PortMoments.portVectorSum4
assert_no_sorry OPH.PortMoments.portVectorSum6
assert_no_sorry OPH.PortMoments.portSum2
assert_no_sorry OPH.PortMoments.portSum4
assert_no_sorry OPH.PortMoments.portSum6
assert_no_sorry OPH.PortMoments.portSum6_at_port
assert_no_sorry OPH.PortMoments.port_coefficients
assert_no_sorry OPH.PortMoments.portSymbolT6_eq
assert_no_sorry OPH.PortMoments.seamSymbolT6_eq

#print axioms OPH.PortMoments.portSum2
#print axioms OPH.PortMoments.portSum4
#print axioms OPH.PortMoments.portSum6
#print axioms OPH.PortMoments.portSum6_at_port
#print axioms OPH.PortMoments.port_coefficients
#print axioms OPH.PortMoments.portSymbolT6_eq
#print axioms OPH.PortMoments.seamSymbolT6_eq
