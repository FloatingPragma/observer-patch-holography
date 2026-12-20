import Std

/-! Earliest possible sign dependence with the transfers held fixed.
The locality statement is a hypothesis on the comparison, and the
index counts active reports. It carries no duration. -/
namespace Spindle.Forecast

/-- On an even incoming total both choices give the same allocation. -/
theorem equal_allocation (n a b : Nat) (even : n % 2 = 0) :
    n / 2 + n % 2 * a = n / 2 + n % 2 * b := by simp [even]

variable {Edge : Type} (reach : Edge → Nat) (change : Nat → Edge → Prop)
  (start : ∀ i, change 0 i → reach i = 0)
  (locality : ∀ t i, change (t + 1) i →
    ∃ j, change t j ∧ reach i ≤ reach j + 1)

include start locality in
/-- Each new contact difference has an earlier cause on that contact
or another contact of one of its two loops. -/
theorem cone (t : Nat) (i : Edge) (h : change t i) : reach i ≤ t := by
  induction t generalizing i with
  | zero => exact Nat.le_of_eq (start i h)
  | succ t ih =>
    obtain ⟨j, hj, step⟩ := locality t i h
    exact Nat.le_trans step (Nat.succ_le_succ (ih j hj))

include start locality in
/-- A changed loop or internal electric report requires an input
with an endpoint in the receiving set. Thus the farther endpoint
of the input is at least d steps from the source corners. -/
theorem unchanged (t d : Nat) (early : t < d) (different : Prop)
    (requires_input : different → ∃ i, change t i ∧ d ≤ reach i) :
    ¬different := by
  intro h
  obtain ⟨i, hi, lower⟩ := requires_input h
  exact Nat.not_le_of_lt early (Nat.le_trans lower (cone reach change start locality t i hi))

open Lean.Grind
variable {F : Type} [CommRing F]

/-- At fixed transfers subtract the electrical gains using the same
four intervals. Only the boundary errors survive. -/
theorem telescope (x y z u v a b c d : F) :
    (y-x-a)+(z-y-b)+(u-z-c)+(v-u-d) = v-x-(a+b+c+d) := by grind

/-- Reflection of one of the measured axes leaves its squared norm
unchanged. The full difference of gains is linear in the reading. -/
theorem reflect (p q x y : F) :
    ((x-p)^2+(y+q)^2)-((x-p)^2+(y-q)^2) = 4*q*y := by grind

/-- A two-component template has an annihilator independent of the
amplitude. The signed background remains in that direction. -/
theorem remove_shape (x y p q a : F) :
    q*(x+a*p)-p*(y+a*q) = q*x-p*y := by grind

variable [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F]

/-- In the common null direction the squared sign totals are x and y
with denominators u and v. Any positive mixture can certify at most
their larger bound, even if one of the denominators vanishes. -/
theorem two_shells (x y u v t b : F) (ht : 0 ≤ t)
    (first : x ≤ b*u) (second : y ≤ b*v) :
    t*x+y ≤ b*(t*u+v) := by
  have h := OrderedRing.mul_le_mul_of_nonneg_left first ht
  have eq : b*(t*u+v) = t*(b*u)+b*v := by grind
  rw [eq]
  grind

end Spindle.Forecast
