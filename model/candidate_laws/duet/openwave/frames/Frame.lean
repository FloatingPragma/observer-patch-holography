import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Conditional frame tests on the five contacts through home 0

The detector supplies the local axis comparisons and their transport in
`survey.py`. A geometric interpretation has to specify which directions those
axes represent. The first test allows an independent choice of sign on each
incident line. The second concerns a launch with three symmetric transverse
directions and conserved impact parameter. These are separate hypotheses.
Neither a spatial frame nor a law of geodesic motion follows from a turn alone.
-/

namespace OPH.Duet.Frame

noncomputable section

/-- Each incidence may choose either direction on its line. -/
def Sign (s : ℝ) : Prop := s = 1 ∨ s = -1

/-- A negative measured cosine and a negative tangent cosine require
the same two signs at that home. -/
theorem equal_signs {s t g : ℝ} (hs : Sign s) (ht : Sign t)
    (tangent : g < 0) (axis : s * t * g < 0) : s = t := by
  rcases hs with rfl | rfl <;> rcases ht with rfl | rfl <;> linarith

/-- The product of the three pairwise cosines does not depend on
orientations. This also tests a proposal using unoriented axes. -/
theorem gram_product {s t u : ℝ} (hs : Sign s) (ht : Sign t) (hu : Sign u)
    (a b c : ℝ) :
    (s * t * a) * (t * u * b) * (u * s * c) = a * b * c := by
  rcases hs with rfl | rfl <;> rcases ht with rfl | rfl <;>
    rcases hu with rfl | rfl <;> ring

/-- For an equiangular tangent triple, three negative axis cosines
already force the common tangent cosine to be negative. -/
theorem tangent_negative {s t u g : ℝ} (hs : Sign s) (ht : Sign t)
    (hu : Sign u) (a : s * t * g < 0) (b : t * u * g < 0)
    (c : u * s * g < 0) : g < 0 := by
  have hn := mul_neg_of_pos_of_neg (mul_pos_of_neg_of_neg a b) c
  rw [gram_product hs ht hu] at hn
  exact lt_of_not_ge (fun h => hn.not_ge (mul_nonneg (mul_nonneg h h) h))

/-- Number the five homes cyclically. Incidences 0 and 1 at each home
point toward the next and previous homes. The transported axis agrees
with its copy at the other end, whereas parallel transport of a segment's
outgoing unit tangent gives the negative of the reverse outgoing tangent.
Their simultaneous identification is precisely the sign equation `edge`.
Only the pair of lines used at each home is needed here. -/
theorem pentagon (s : Fin 5 → Fin 3 → ℝ) (g : Fin 5 → ℝ)
    (sign : ∀ i j, Sign (s i j))
    (tangent : ∀ i, g i < 0)
    (axis : ∀ i, s i 0 * s i 1 * g i < 0)
    (edge : ∀ i, s i 0 = -s (i + 1) 1) : False := by
  have step (i : Fin 5) : s i 1 = -s (i + 1) 1 :=
    (equal_signs (sign i 0) (sign i 1) (tangent i) (axis i)).symm.trans (edge i)
  have a : s 0 1 = -s 1 1 := step 0
  have b : s 1 1 = -s 2 1 := step 1
  have c : s 2 1 = -s 3 1 := step 2
  have d : s 3 1 = -s 4 1 := step 3
  have e : s 4 1 = -s 0 1 := step 4
  rcases sign 0 1 with h | h <;> linarith

/-- Equiangular tangents suffice, without prespecifying the sign
or value of their cosine at any of the five homes. -/
theorem equiangular_pentagon (s : Fin 5 → Fin 3 → ℝ) (g : Fin 5 → ℝ)
    (sign : ∀ i j, Sign (s i j))
    (axis : ∀ i j k, j ≠ k → s i j * s i k * g i < 0)
    (edge : ∀ i, s i 0 = -s (i + 1) 1) : False := by
  refine pentagon s g sign ?_ (fun i => axis i 0 1 (by decide)) edge
  intro i
  exact tangent_negative (sign i 0) (sign i 1) (sign i 2)
    (axis i 0 1 (by decide)) (axis i 1 2 (by decide)) (axis i 2 0 (by decide))

/-- Pairwise cosine for the three directed doublet axes. -/
def portCos : ℝ := -(1 / Real.sqrt 5)

/-- The squared radius of the midpoint of two unit contact bearings
with cosine √5/3 in the reconstruction of Duet's paired chart. -/
def splitSq : ℝ := (1 + Real.sqrt 5 / 3) / 2

/-- Launch at unit radius. The transverse component is the sine of
the angle with the radial direction. -/
def impactSq : ℝ := 2 * (1 - portCos) / 3

/-- Three unit directions with common radial component and transverse
directions 120 degrees apart. Both premises concern one launch. -/
theorem launch {x b : ℝ} (unit : x^2 + b^2 = 1)
    (cosine : x^2 - b^2 / 2 = portCos) : b^2 = impactSq := by
  unfold impactSq
  linarith

theorem port_cos_exact : portCos = -Real.sqrt 5 / 5 := by
  have h : 0 < Real.sqrt 5 := Real.sqrt_pos.2 (by norm_num)
  unfold portCos
  rw [neg_div, neg_inj, div_eq_div_iff h.ne' (by norm_num : (5 : ℝ) ≠ 0)]
  rw [← sq, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 5), one_mul]

theorem split_gap : impactSq - splitSq = (5 - Real.sqrt 5) / 30 := by
  unfold impactSq splitSq
  rw [port_cos_exact]
  ring

theorem split_lt_impact : splitSq < impactSq := by
  have h : Real.sqrt 5 < 5 := by
    nlinarith [Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 5)]
  linarith [split_gap]

/-- In the proposed spatial interpretation, conservation gives
`b = r * w` with `w` the transverse component at the split.
No choice of the radial metric coefficient occurs in the bound. -/
theorem no_spatial_split {x b r w : ℝ}
    (unit : x^2 + b^2 = 1) (cosine : x^2 - b^2 / 2 = portCos)
    (radius : r^2 = splitSq) (angle : w^2 ≤ 1) (conserved : b = r * w) :
    False := by
  have reach : b^2 ≤ r^2 := by
    rw [conserved, mul_pow]
    exact mul_le_of_le_one_right (sq_nonneg _) angle
  rw [launch unit cosine, radius] at reach
  exact split_lt_impact.not_ge reach

theorem optical_ratio : impactSq * ((5 + Real.sqrt 5) / 8) = splitSq := by
  unfold impactSq splitSq
  rw [port_cos_exact]
  nlinarith [Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 5)]

/-- In a static optical interpretation, `L` is the lapse at the split
divided by that at launch. The relation `b * L = r * w` is the hypothesized
conservation of optical impact parameter. The theorem gives a necessary
bound, without identifying the lapse with any measured local clock. -/
theorem lapse_limit {x b r w L : ℝ}
    (unit : x^2 + b^2 = 1) (cosine : x^2 - b^2 / 2 = portCos)
    (radius : r^2 = splitSq) (angle : w^2 ≤ 1)
    (conserved : b * L = r * w) :
    L^2 ≤ (5 + Real.sqrt 5) / 8 := by
  have h : 0 < splitSq := by
    unfold splitSq
    linarith [Real.sqrt_nonneg 5]
  apply le_of_mul_le_mul_left _ (h.trans split_lt_impact)
  rw [optical_ratio, ← launch unit cosine, ← mul_pow, conserved, mul_pow, ← radius]
  exact mul_le_of_le_one_right (sq_nonneg _) angle

assert_no_sorry equal_signs
assert_no_sorry gram_product
assert_no_sorry tangent_negative
assert_no_sorry pentagon
assert_no_sorry equiangular_pentagon
assert_no_sorry launch
assert_no_sorry port_cos_exact
assert_no_sorry split_gap
assert_no_sorry split_lt_impact
assert_no_sorry no_spatial_split
assert_no_sorry optical_ratio
assert_no_sorry lapse_limit

end
end OPH.Duet.Frame
