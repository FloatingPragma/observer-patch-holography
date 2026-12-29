import Mathlib.Tactic

namespace OPH.PaidTransport

variable {V A : Type*} [DecidableEq V] [AddCommGroup A]

/-- The signed difference from the quiet comparison is concentrated at one station. -/
def point (u : V) (c : A) : V → A :=
  fun w => if w = u then c else 0

/-- The recipient's stock gains q(v). The payer's stock and ready door
    together lose q(v) under the calibrated three-door rule. -/
def pay (d q : V → A) (u v : V) : V → A :=
  fun w => d w + (if w = v then q v else 0) - (if w = u then q v else 0)

/-- The entire receiver increment of an admitted stock-and-door quantity,
    including a vector-valued one, is independent of the paying port. -/
theorem receiver_increment (d q : V → A) {u v : V} (different : u ≠ v) :
    pay d q u v v - d v = q v := by
  simp [pay, different.symm]

theorem follows_iff (q : V → A) {u v : V} (different : u ≠ v) (c : A) :
    pay (point u c) q u v = point v c ↔ q v = c := by
  constructor
  · intro h
    have hv := congrFun h v
    simpa [pay, point, different.symm] using hv
  · rintro rfl
    funext w
    by_cases hu : w = u
    · subst w
      simp [pay, point, different]
    · simp [pay, point, hu]

/-- Any two point-localized labels that both travel on the same one-unit
    receipt have equal values, even when their preparations differ. -/
theorem same_receipt (q : V → A) {u₁ u₂ v : V} {a b : A}
    (h₁ : u₁ ≠ v) (h₂ : u₂ ≠ v)
    (first : pay (point u₁ a) q u₁ v = point v a)
    (second : pay (point u₂ b) q u₂ v = point v b) : a = b :=
  ((follows_iff q h₁ a).mp first).symm.trans ((follows_iff q h₂ b).mp second)

/-- A quiet receiver can follow the same preparation through either arm
    exactly when both recipients have its measured gain. -/
theorem either_exit (q : V → A) {x y r : V} (hy : x ≠ y) (hr : x ≠ r) (c : A) :
    (pay (point x c) q x y = point y c ∧ pay (point x c) q x r = point r c) ↔
    (q y = c ∧ q r = c) := by
  rw [follows_iff q hy, follows_iff q hr]

/-- Granting a unit to either of the two reciprocal payers and letting it pay
    back gives the same additive increment as a local grant at x, whenever
    this meter carries the arrived label intact through both outgoing doors. -/
theorem reciprocal_hits (q : V → A) {x y r : V} (hy : x ≠ y) (hr : x ≠ r)
    (both : pay (point x (q x)) q x y = point y (q x) ∧
            pay (point x (q x)) q x r = point r (q x)) :
    pay (point y (q y)) q y x = point x (q x) ∧
    pay (point r (q r)) q r x = point x (q x) := by
  obtain ⟨a, b⟩ := (either_exit q hy hr (q x)).mp both
  constructor
  · rw [a]
    exact (follows_iff q hy.symm (q x)).mpr rfl
  · rw [b]
    exact (follows_iff q hr.symm (q x)).mpr rfl

/-- At a three-door working station which restores its register on a full
    turn, equality on two neighbours fixes the gain at the third. -/
theorem third_door {a x y r : A} (cycle : x + x + x = a + y + r)
    (first : y = x) (second : r = x) : a = x := by
  rw [first, second] at cycle
  exact (add_right_cancel (add_right_cancel cycle)).symm

end OPH.PaidTransport
