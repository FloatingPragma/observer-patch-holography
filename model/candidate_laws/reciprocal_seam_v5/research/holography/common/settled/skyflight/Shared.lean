import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Consequences of counting all elapsed ticks between each port's deliveries.
    Only the balance equations use the existence of long-run rates. -/
namespace V5Common.Shared

theorem balance {a b r n : ℝ} (pa : 0 < 1+r) (pb : 0 < 1-r)
    (plus : (1+r)*a=n) (minus : (1-r)*b=n)
    (lapse : n^2=1-r^2) :
    a*b=1 ∧ b-a=2*r/n ∧ b+a=2/n := by
  have hp : 0 < n^2 := by nlinarith [mul_pos pa pb]
  have hn : n≠0 := by
    intro e
    rw [e] at hp
    linarith
  have p := congrArg (fun x => x*a) minus
  have q := congrArg (fun x => x*b) plus
  dsimp at p q
  have h : a*b=1 := by
    apply mul_right_cancel₀ (mul_pos pa pb).ne'
    calc
      a*b*((1+r)*(1-r))=((1+r)*a)*((1-r)*b) := by ring
      _ = 1*((1+r)*(1-r)) := by rw [plus,minus]; linarith
  refine ⟨h,?_,?_⟩
  · apply (eq_div_iff hn).2
    linarith [congrArg (fun x => x*r) h]
  · apply (eq_div_iff hn).2
    linarith

theorem distortion {a b t ε : ℝ} (ha : 0<a) (hb : 0<b)
    (near : 1-ε ≤ t*a) (far : t*b ≤ 1+ε) :
    (b-a)/(b+a) ≤ ε := by
  apply (div_le_iff₀ (by linarith : 0 < b+a)).2
  linarith [mul_le_mul_of_nonneg_right near hb.le,mul_le_mul_of_nonneg_right far ha.le]

end V5Common.Shared
