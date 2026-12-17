import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Consequences of the first-delivery law. Geometric interpretation is separate. -/
namespace V5Common.FirstDelivery

noncomputable section

def wait (p : ℝ) := -Real.log p

theorem serial {p q : ℝ} (hp : 0 < p) (hq : 0 < q) :
    wait (p*q) = wait p + wait q := by
  unfold wait
  rw [Real.log_mul hp.ne' hq.ne']
  ring

theorem opposite {p q : ℝ} (hp : 0 < p) (hq : 0 < q) :
    wait q - wait p = Real.log (p/q) := by
  unfold wait
  rw [Real.log_div hp.ne' hq.ne']
  ring

theorem spread {p q r : ℝ} (hp : 0 < p) (hq : 0 < q) (total : p+q=1)
    (signal : p-q=r) :
    wait p+wait q=Real.log 4-Real.log (1-r^2) := by
  have e : (1-r^2) = 4*(p*q) := by
    rw [←signal]
    nlinarith [congrArg (fun x : ℝ => x^2) total]
  rw [e, Real.log_mul (by norm_num) (mul_pos hp hq).ne', ← serial hp hq]
  unfold wait
  ring

end
end V5Common.FirstDelivery
