import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Closing the nine-station survey. Work in arbitrary real inner product
space. The calibrated distance readings are inputs, with no global frame,
step labelling or assumption on the ambient dimension. -/

namespace ReciprocalSeamV4.JoinedRange
open scoped InnerProductSpace

/-- Signed sample on the twelve angles, grouped in opposite pairs.
The polynomial p is the even part in the variable cos θ. -/
theorem twelve (a b c d e f t : ℝ) (ht : t^2=3)
    (p : ℝ → ℝ) (hp : ∀ x, p x = a+b*x+c*x^2+d*x^3+e*x^4+f*x^5) :
    73*p 1 + (-48-24*t)*p (t/2) + 24*p (1/2) - 12*p 0 +
      8*p (-1/2) + (-48+24*t)*p (-t/2) + 3*p (-1) =
       6*(b+2*c+3*d+4*e+5*f) := by
  simp only [hp]
  apply sub_eq_zero.mp
  calc
    _ = (-24*(b+c)-6*(t^2+3)*(d+e)-3/2*(t^4+3*t^2+9)*f)*(t^2-3) := by ring
    _ = 0 := by rw [ht, sub_self, mul_zero]

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

omit [InnerProductSpace ℝ V] in
private theorem vanishes (x : V) (h : ‖x‖^2 = 0) : x = 0 :=
  norm_eq_zero.mp (sq_eq_zero_iff.mp h)

/-- C is the origin, D = a and B = b. The AC and CE radii,
the long AE reading and the unit end contacts fix A and E. -/
theorem ends (A E a b : V) (L : ℝ)
    (ac : ‖A‖^2=L) (ce : ‖E‖^2=L) (ae : ‖A-E‖^2=4*L)
    (bc : ‖b‖^2=1) (cd : ‖a‖^2=1) (bd : ‖b-a‖^2=L)
    (ab : ‖A-b‖^2=1) (de : ‖E-a‖^2=1) :
    A = b-a ∧ E = -(b-a) := by
  have opp : E = -A := by
    apply eq_neg_of_add_eq_zero_left
    rw [add_comm]
    apply vanishes
    rw [norm_add_sq_real]
    rw [norm_sub_sq_real] at ae
    linarith
  rw [opp, norm_sub_sq_real, inner_neg_left, norm_neg] at de
  rw [norm_sub_sq_real] at ab
  have fixed : A = b-a := by
    apply sub_eq_zero.mp
    apply vanishes
    rw [norm_sub_sq_real, inner_sub_right]
    linarith
  exact ⟨fixed, by rw [opp, fixed]⟩

/-- G = a+g and H = G+h. CH is the second comparison between surveys. -/
theorem nextArm (a g h : V) (q : ℝ)
    (cd : ‖a‖^2=1) (dg : ‖g‖^2=1) (gh : ‖h‖^2=1)
    (cg : ‖a+g‖^2=2+2*q) (dh : ‖g+h‖^2=2+2*q)
    (ch : ‖a+g+h‖^2=5+4*q) : h = a := by
  rw [norm_add_sq_real, inner_add_left] at ch
  rw [norm_add_sq_real] at dh
  apply sub_eq_zero.mp
  apply vanishes
  rw [norm_sub_sq_real, real_inner_comm a h]
  linarith

/-- F = b+f and I = a+g+j. FI is the last comparison between surveys.
AF, EG and HI are written after substituting the first two conclusions. -/
theorem lastArms (a b f g j : V) (q : ℝ)
    (cd : ‖a‖^2=1) (bc : ‖b‖^2=1) (bf : ‖f‖^2=1)
    (dg : ‖g‖^2=1) (gi : ‖j‖^2=1)
    (bd : ‖a-b‖^2=2+2*q) (af : ‖a+f‖^2=2+2*q)
    (cg : ‖a+g‖^2=2+2*q) (hi : ‖a-j‖^2=2+2*q)
    (eg : ‖b+g‖^2=2+2*q) (di : ‖g+j‖^2=2+2*q)
    (fi : ‖(b+f)-(a+g+j)‖^2=1) : f = g ∧ j = b := by
  rw [norm_sub_sq_real] at bd hi
  rw [norm_add_sq_real] at af cg eg di
  have hit : a+((b+f)-(a+g+j)) = 0 := by
    apply vanishes
    rw [norm_add_sq_real, inner_sub_right]
    simp only [inner_add_right, real_inner_self_eq_norm_sq]
    linarith
  have t := congrArg (fun z => ⟪g,z⟫_ℝ) hit
  simp only [inner_add_right, inner_sub_right, inner_zero_right,
    real_inner_self_eq_norm_sq, real_inner_comm b g] at t
  have fixed : f = g := by
    apply sub_eq_zero.mp
    apply vanishes
    rw [norm_sub_sq_real, real_inner_comm g f]
    linarith
  rw [fixed, ← add_sub_assoc, ← add_assoc, add_comm a b,
      add_assoc b, sub_eq_zero] at hit
  rw [add_comm b, add_right_inj] at hit
  exact ⟨fixed, hit.symm⟩

/-- For arbitrary mixtures the mean square about the origin cancels.
The receiver measuring at u determines this projection of the mean. -/
theorem projection (u x : V) (m₀ m : ℝ)
    (reading : m = m₀ + ‖u‖^2 - 2*⟪x,u⟫_ℝ) :
    (‖u‖^2 + m₀ - m)/2 = ⟪x,u⟫_ℝ := by
  rw [reading]
  ring

/-- On either triple the sum of the three unit axes equals 2u+v.
The observable is the mean coordinate along the common normal. -/
theorem height (u v x : V) (m₀ m₁ m₂ q z : ℝ)
    (first : m₁ = m₀ + ‖u‖^2 - 2*⟪x,u⟫_ℝ)
    (second : m₂ = m₀ + ‖v‖^2 - 2*⟪x,v⟫_ℝ)
    (normal : ⟪x,u+u+v⟫_ℝ = (1-2*q)*z) (pos : 0 < 1-2*q) :
    (2*‖u‖^2+‖v‖^2+3*m₀-2*m₁-m₂)/(2*(1-2*q)) = z := by
  rw [div_eq_iff (mul_pos (by norm_num) pos).ne']
  simp only [inner_add_right] at normal
  linarith only [first, second, normal]

/-- Each step adds one to the coordinate sum and the next subtracts
one. No bound on the number of steps is needed. -/
theorem twoLevels (s : ℕ → ℤ) (base : s 0 = 0) (first : s 1 = 1)
    (alternating : ∀ n, s (n+2) - s (n+1) = -(s (n+1) - s n)) (n : ℕ) :
    s n = 0 ∨ s n = 1 := by
  have two : ∀ k, s k + s (k+1) = 1 := by
    intro k
    induction k with
    | zero => rw [base, first, zero_add]
    | succ k ih => linarith only [ih, alternating k]
  induction n with
  | zero => exact Or.inl base
  | succ n ih =>
    rcases ih with h | h
    · exact Or.inr (by linarith only [two n, h])
    · exact Or.inl (by linarith only [two n, h])

assert_no_sorry twelve
assert_no_sorry ends
assert_no_sorry nextArm
assert_no_sorry lastArms
assert_no_sorry projection
assert_no_sorry height
assert_no_sorry twoLevels

end ReciprocalSeamV4.JoinedRange
