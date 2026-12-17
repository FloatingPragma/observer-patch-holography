import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Local-time calibration on a monitored guide and the exact guarded
    comparison for any finite string of charge and zero-slot encounters. -/
namespace V5Common.Journey

noncomputable section

structure Four where
  a : ℝ
  b : ℝ
  c : ℝ
  d : ℝ

inductive Encounter
  | left | middle | right | noChange

def avg (r : Four) : Encounter → Four
  | .left => ⟨(r.a+r.b)/2,(r.a+r.b)/2,r.c,r.d⟩
  | .middle => ⟨r.a,(r.b+r.c)/2,(r.b+r.c)/2,r.d⟩
  | .right => ⟨r.a,r.b,(r.c+r.d)/2,(r.c+r.d)/2⟩
  | .noChange => r

def Ordered (r : Four) : Prop :=
  r.a ≤ r.b ∧ r.b ≤ r.c ∧ r.c ≤ r.d ∧ r.a < r.d ∧ r.a+r.b+r.c+r.d = 0

theorem preserved {r : Four} (h : Ordered r) (e : Encounter) : Ordered (avg r e) := by
  obtain ⟨h1,h2,h3,h4,h5⟩ := h
  cases e <;> simp only [Ordered,avg] <;> exact ⟨by linarith,by linarith,
    by linarith,by linarith,by linarith⟩

theorem right_half {r : Four} (h : Ordered r) : 0 < r.c + r.d := by
  obtain ⟨h1,h2,h3,h4,h5⟩ := h
  linarith

def launch : Four := ⟨-1/2,-1/2,1/2,1/2⟩

theorem any_trace (ops : List Encounter) :
    let v := ops.foldl avg launch
    0 < v.c+v.d ∧ 2*((v.a+v.b)/2) = -(v.c+v.d) := by
  have step : ∀ (l : List Encounter) (r : Four), Ordered r → Ordered (l.foldl avg r) := by
    intro l
    induction l with
    | nil => exact fun _ h => h
    | cons e _ ih => exact fun _ h => ih _ (preserved h e)
  have ord := step ops launch (by norm_num [launch,Ordered])
  exact ⟨right_half ord, by linarith [ord.2.2.2.2]⟩

/-- Terminal left/right positive parts are accumulated separately.
    L, M and R are independently inferred drift sums below, at and
    above the birth contact. No assumption of memoryless motion. -/
theorem ranges {u v p g L M R : ℝ} (hp : 0 < p) (hq : p < 1)
    (left : (1-p)*u = -L+(g-M)/2) (right : p*v = R+(g+M)/2) :
    (g-2*L-M)/(2*(1-p)) = u ∧ (g+2*R+M)/(2*p) = v := by
  constructor
  · apply (div_eq_iff (by linarith : 2*(1-p) ≠ 0)).2
    linarith
  · apply (div_eq_iff (by linarith : 2*p ≠ 0)).2
    linarith

theorem corrected {u v p g L M R : ℝ} (h : 0 < u+v)
    (left : (1-p)*u = -L+(g-M)/2) (right : p*v = R+(g+M)/2) :
    g/2-(v*L+(v-u)*M/2-u*R)/(u+v) = u*v/(u+v) := by
  field_simp
  linarith [congrArg (fun x => v*x) left, congrArg (fun x => u*x) right]

/-- A scalar port obtained by eliminating the disjoint left and right
    interiors has a zero mixed difference in its inverse Green function. -/
theorem four_cuts {a b c d u v x y : ℝ} (h1 : a = u+x)
    (h2 : b = v+x) (h3 : c = u+y) (h4 : d = v+y) : a-b-c+d = 0 := by linarith

/-- A fixed extra coefficient per occupied site cannot account for
    the fourth unmarked perturbation on the measured support. -/
theorem fixed_cost {n pulse entropy : ℝ} (hN : n = 0) (hP : pulse = 0)
    (hS : 0 < entropy) (α β : ℝ) : entropy ≠ α*n+β*pulse := by
  rw [hN,hP,mul_zero,mul_zero,add_zero]
  exact hS.ne'

/-- Imbalances use B minus D. The auxiliary settings predict the
    withheld D count, including leakage and unsuccessful selections. -/
theorem held_detector {X Y N Z₁ Z₃ D : ℝ}
    (aux₁ : Z₁ = -(X+Y)/2) (aux₃ : Z₃ = (X-Y)/2)
    (direct : D = (N+Y)/2) : D = (N-Z₁-Z₃)/2 := by
  linarith

assert_no_sorry held_detector
assert_no_sorry any_trace
assert_no_sorry corrected
assert_no_sorry ranges
assert_no_sorry four_cuts
assert_no_sorry fixed_cost
#print axioms any_trace
#print axioms corrected

end
end V5Common.Journey
