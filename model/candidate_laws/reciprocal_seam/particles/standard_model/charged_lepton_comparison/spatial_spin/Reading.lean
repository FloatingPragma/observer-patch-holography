import Mathlib.Tactic

/-! Receiver implications for the charged junction and the finite turn test.
The registered matrices and connected projector supports are checked separately. -/
namespace ReciprocalSeam.ChargedReading

/-- On the six source words ordered as in the receipt, each distinct way
to lose the hub charge has precisely two incoming hops of equal amplitude. -/
theorem hub_loss_zero (a b c d e f : ℂ) :
    (c + d = 0 ∧ a + f = 0 ∧ b + e = 0 ∧ a + b = 0 ∧ c + e = 0 ∧ d + f = 0) ↔
    (b = -a ∧ c = -a ∧ d = a ∧ e = a ∧ f = -a) := by
  constructor
  · rintro ⟨h₁,h₂,h₃,h₄,h₅,h₆⟩
    refine ⟨?_,?_,?_,?_,?_⟩
    · linear_combination h₄
    · linear_combination h₅ - h₃ + h₄
    · linear_combination h₆ - h₂
    · linear_combination h₃ - h₄
    · linear_combination h₂
  · rintro ⟨rfl,rfl,rfl,rfl,rfl⟩
    simp

/-- A diagonal phase gate commuting with a projector has the same phase
on every pair of sharp words joined by a nonzero projector entry. -/
theorem phase_on_component {ι : Type*} (p : ι → ι → ℂ) (z : ι → ℂ)
    (commutes : ∀ i j, z i * p i j = p i j * z j) {i j : ι}
    (path : Relation.ReflTransGen (fun a b => p a b ≠ 0) i j) : z i = z j := by
  induction path with
  | refl => rfl
  | @tail a b _ edge ih =>
    apply ih.trans
    apply mul_right_cancel₀ edge
    rw [commutes,mul_comm]

/-- A normalized spatial turn through one fifth of a full revolution has
a fifth power equal to a scalar. If its twenty-fourth power is also scalar,
the turn itself can have no nontrivial action on observed rays. -/
theorem scalar_if_closed {G : Type*} [Group G] (r : G)
    (five : r^5 = 1) (twentyFour : r^24 = 1) : r = 1 := by
  calc
    r = r^24 * r := by rw [twentyFour,one_mul]
    _ = r^(5 * 5 : ℕ) := by rw [← pow_succ]
    _ = 1 := by rw [pow_mul,five,one_pow]

/-- The within-ray classes are either singletons or pairs. A twelfth
power preserving each such class is the identity after another repetition. -/
theorem closes_in_twentyFour {ι : Type*} (r : Equiv.Perm ι)
    (second : ∀ i, (r^12) ((r^12) i) = i) : r^24 = 1 := by
  ext i
  rw [show (24 : ℕ) = 12 + 12 by decide, pow_add]
  exact second i

/-- A comparison of pulse orders cancels *any* common complex factor,
including the phase that a parked reference would retain. -/
theorem order_dark {R : Type*} [Ring R] [Algebra ℂ R] (U V : R)
    (anti : U * V = -(V * U)) (a b : ℂ) :
    (a • U) * (b • V) + (b • V) * (a • U) = 0 := by
  simp only [smul_mul_assoc, mul_smul_comm, smul_smul, anti, smul_neg]
  rw [mul_comm b a, neg_add_cancel]

/-- Choose the largest coefficient x in a real dependence of the three
unit detector directions. Dot with its direction. One of the resulting
two overlaps has absolute value at least a half. -/
theorem coplanar_obstruction {a b x y z : ℝ} (pos : 0 < |x|)
    (hy : |y| ≤ |x|) (hz : |z| ≤ |x|) (row : x + a * y + b * z = 0) :
    1 / 2 ≤ |a| ∨ 1 / 2 ≤ |b| := by
  by_contra! h
  have h₁ : |a * y| < 1 / 2 * |x| := by
    rw [abs_mul]
    exact lt_of_le_of_lt (mul_le_mul_of_nonneg_left hy (abs_nonneg _))
      (mul_lt_mul_of_pos_right h.1 pos)
  have h₂ : |b * z| < 1 / 2 * |x| := by
    rw [abs_mul]
    exact lt_of_le_of_lt (mul_le_mul_of_nonneg_left hz (abs_nonneg _))
      (mul_lt_mul_of_pos_right h.2 pos)
  have hu : |a * y + b * z| = |x| := by
    rw [show a * y + b * z = -x by linarith, abs_neg]
  linarith [abs_add_le (a*y) (b*z)]

/-- Here r is the negative pair dot product of the three sky rays.
The left side is the discrepancy of one measured same-sign probability. -/
theorem angular_error {a r : ℝ} (neg : r ≤ 0) (large : 1 / 2 ≤ |a|) :
    (1 + 2 * r) / 4 ≤ |(1 + a) / 2 - (1 + r) / 2| := by
  rcases le_abs.mp large with h | h
  · exact le_trans (by linarith) (le_abs_self _)
  · exact le_trans (by linarith) (neg_le_abs _)

end ReciprocalSeam.ChargedReading
