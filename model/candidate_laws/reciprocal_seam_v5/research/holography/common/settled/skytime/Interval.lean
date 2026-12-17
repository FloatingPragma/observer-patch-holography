import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Rates on the paired local record clock. -/
namespace V5Common.SkyTime

/-- The chance of a new longitudinal disagreement is the same in both
    orientations. -/
theorem disagreement (r : ℝ) :
    (1+r)/2*((1-r)/2)+(1-r)/2*((1+r)/2)=(1-r^2)/2 := by
  ring

/-- On two fair sequential reports the count difference stays still
    with chance one half. A geometrically interrupted walk starting at
    zero has the following first-return recursion in its generating
    function F. -/
theorem return_rate {d F : ℝ}
    (step : F = (1-d)/2+(1-d)/4*(1/(1-F/2-(1-d)/4))*(1-d)/2)
    (hd : 0<d) (small : F≤1) : (1-F)^2=d := by
  have hp : 0 < 1-F/2-(1-d)/4 := by linarith
  set z := 1-F/2-(1-d)/4 with hz
  field_simp at step
  rw [hz] at step
  linarith

/-- If F is the chance that equality occurs before the first disagreement,
    its complement is d times the expected number m of paired records. -/
theorem rate {m F d : ℝ} (hd : 0 < d)
    (nohit : 1-F = m*d) (root : (1-F)^2=d) :
    (1/m)^2=d := by
  rw [nohit] at root
  have hm : m ≠ 0 := by
    intro he
    rw [he] at root
    linarith
  field_simp
  apply mul_right_cancel₀ hd.ne'
  linarith

end V5Common.SkyTime
