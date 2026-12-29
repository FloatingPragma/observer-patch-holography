import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic

namespace OPH.FaceHeight

noncomputable section

/-- Chart with origin midway between distinct apices 9 and 11, and z-axis
along their measured separation. Take the squared range to the lower apex
minus the squared range to the upper apex. -/
def sqRange (x y z apexZ : ℝ) := x^2 + y^2 + (z-apexZ)^2

theorem squared_range_difference (x y z d : ℝ) :
    sqRange x y z (-(d/2)) - sqRange x y z (d/2) = 2*d*z := by
  unfold sqRange
  ring

/-- For vertex readings at 13, 47 and 51, equality to the two apices
puts each vertex in the bisector plane. A noncollinear triple spans it. -/
theorem three_vertices_on_bisector (x y z : Fin 3 → ℝ) (d : ℝ) (hd : 0<d)
    (same : ∀ i, sqRange (x i) (y i) (z i) (-(d/2)) = sqRange (x i) (y i) (z i) (d/2)) :
    ∀ i, z i = 0 := by
  intro i
  have h := squared_range_difference (x i) (y i) (z i) d
  rw [same i, sub_self] at h
  exact (mul_eq_zero.mp h.symm).resolve_left (by positivity)

/-- Put 13 at the origin and 6 at (0,0,a) after the perpendicular-bisector
argument. Any apex at range 2a from 13 and a from 6 has this one position.
Applying the result to both 9 and 11 contradicts their positive separation. -/
theorem unique_apex (a x y z : ℝ) (ha : 0 < a)
    (from13 : sqRange x y z 0 = (2*a)^2)
    (from6 : sqRange x y z a = a^2) : x = 0 ∧ y = 0 ∧ z = 2*a := by
  unfold sqRange at from13 from6
  have product : a*(z-2*a) = 0 := by nlinarith [from13, from6]
  have axis := (mul_eq_zero.mp product).resolve_left ha.ne'
  have hz : z = 2*a := by linarith
  rw [hz] at from13
  constructor
  · have : x^2 = 0 := by nlinarith [sq_nonneg x, sq_nonneg y]
    simpa using this
  constructor
  · have : y^2 = 0 := by nlinarith [sq_nonneg x, sq_nonneg y]
    simpa using this
  exact hz

/-- After translating a face vertex to the origin, take (a,b,0) and (c,d,0)
as the two face edges. (p,q,z) is the displacement to the apex. -/
def det3 (a b c d e f g h i : ℝ) := a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

def tetraVolume (a b c d p q z : ℝ) := |det3 a b 0 c d 0 p q z|/6

def baseArea (a b c d : ℝ) := |a*d-b*c|/2

theorem mirrored_volume (a b c d p q span : ℝ) (hs : 0 ≤ span) :
    tetraVolume a b c d p q (span/2) + tetraVolume a b c d p q (-(span/2)) =
      baseArea a b c d * span/3 := by
  have det (z : ℝ) : det3 a b 0 c d 0 p q z = (a*d-b*c)*z := by unfold det3; ring
  unfold tetraVolume baseArea
  simp only [det, abs_mul, abs_neg, abs_of_nonneg (show 0 ≤ span/2 by positivity)]
  ring

/-- Volume is matched separately for each tested pair. No absolute
numerical volume or time calibration is used in the direction of the test. -/
theorem area_gain_shortens (odd even do_ de : ℝ) (ha : 0 ≤ even) (ho : 0<do_)
    (volume : odd*do_/3 = even*de/3) (gain : even<odd) : do_<de := by
  by_contra! h
  have h₁ := mul_lt_mul_of_pos_right gain ho
  have h₂ := mul_le_mul_of_nonneg_left h ha
  linarith

theorem some_pair_shortens (odd even do_ de : Fin 8 → ℝ)
    (nonneg : ∀ i, 0 ≤ even i) (positive : ∀ i, 0 < do_ i)
    (matched : ∀ i, odd i*do_ i/3=even i*de i/3)
    (entropy : 0 < ∑ i, (odd i-even i)) :
    ∃ i, do_ i < de i := by
  by_contra! h
  have each (i : Fin 8) : odd i-even i ≤ 0 := by
    by_contra! g
    exact (not_lt_of_ge (h i)) (area_gain_shortens _ _ _ _ (nonneg i) (positive i)
      (matched i) (by linarith))
  have total : (∑ i, (odd i-even i)) ≤ 0 := Finset.sum_nonpos (fun i _ => each i)
  linarith

theorem fractional_identity (odd even do_ de : ℝ) (hd : 0<de)
    (volume : odd*do_/3=even*de/3) :
    odd*((de-do_)/de)=odd-even := by
  field_simp
  linarith

/-- If the seven other pairs carry positive required total B, at least one
fractional shortening reaches B divided by the sum of their odd area caps.
All areas and B must use one scale. Individual contrasts may be negative. -/
theorem seven_pair_fraction (odd even do_ de cap : Fin 7 → ℝ) (B : ℝ)
    (hB : 0<B) (area : ∀ i, 0<odd i) (span : ∀ i, 0<de i)
    (upper : ∀ i, odd i ≤ cap i) (matched : ∀ i, odd i*do_ i/3=even i*de i/3)
    (budget : B ≤ ∑ i, (odd i-even i)) :
    ∃ i, B/(∑ j, cap j) ≤ (de i-do_ i)/de i := by
  have hsum : 0 < ∑ j, cap j :=
    Finset.sum_pos (fun j _ => lt_of_lt_of_le (area j) (upper j)) Finset.univ_nonempty
  have ratio : 0 < B/(∑ j, cap j) := div_pos hB hsum
  by_contra! h
  have each (i : Fin 7) : odd i-even i < cap i*(B/(∑ j, cap j)) := by
    rw [← fractional_identity _ _ _ _ (span i) (matched i)]
    exact lt_of_lt_of_le (mul_lt_mul_of_pos_left (h i) (area i))
      (mul_le_mul_of_nonneg_right (upper i) ratio.le)
  have hs := Finset.sum_lt_sum_of_nonempty (s := (Finset.univ : Finset (Fin 7)))
    Finset.univ_nonempty (fun i _ => each i)
  rw [← Finset.sum_mul, mul_div_cancel₀ _ hsum.ne'] at hs
  linarith

end

end OPH.FaceHeight
