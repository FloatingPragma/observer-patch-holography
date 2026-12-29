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

end OPH.PaidTransport
