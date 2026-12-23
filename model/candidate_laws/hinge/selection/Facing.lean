import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-! Two tilted contacts. Variables are unknown signed means at reused labels.
No positive support, division by a branch probability or predetermined rates. -/
namespace Crossing.Hinge

theorem facing (c s p e m j t q g h : ℝ)
    (tz : p=c^2) (tx : (1+p)*e=1-p)
    (ty : (1-c*s)*q=s-c)
    (ux : 2*m=(1+p)*e+1-p)
    (uy : 2*p=(1+m)*t+1-m)
    (uz : m=s^2)
    (uj : 2*s=(1+m)*j)
    (dx : 2*g=(1+g)*j)
    (dy : 2*h=(1+h)*q)
    (dt : 2*h=(1+g)*t+1-g) :
    (c=3/5 ∧ s=4/5) ∨ (c= -1 ∧ s=0) := by
  have unit : c^2+s^2=1 := by linarith
  have ht : (1+s^2)*t=1-s^2 := by rw [← uz]; linarith
  have hj : 2*s=(1+s^2)*j := by rw [← uz]; exact uj
  let A := 1+s^2-s
  let B := 2-2*c*s-s+c
  have hg : A*g=s := by
    unfold A
    linear_combination ((1+s^2)*dx - (1+g)*hj)/2
  have hp : A*(1+g)=1+s^2 := by unfold A at *; linarith
  have hh : A*h=1-s := by
    unfold A at *
    linear_combination ((1+s^2-s)*dt + t*hp + ht - hg)/2
  have hb : B*h=s-c := by
    unfold B
    linear_combination (1-c*s)*dy + (1+h)*ty
  have eq : (c+1)*((4+c-3*c^2)-(5-c)*s)=0 := by
    unfold A B at *
    linear_combination (1+s^2-s)*hb - (2-2*c*s-s+c)*hh + (s-3*c-2)*unit
  rcases mul_eq_zero.mp eq with neg | same
  · right
    have H : c= -1 := by linarith
    rw [H] at unit
    exact ⟨H, by by_contra hs; nlinarith [sq_pos_of_ne_zero hs]⟩
  have poly : (c+1)*(5*c-3)*(2*c^2-4*c+3)=0 := by
    linear_combination ((4+c-3*c^2)+(5-c)*s)*same + (5-c)^2*unit
  have pos : 2*c^2-4*c+3 ≠ 0 := by nlinarith [sq_nonneg (c-1)]
  rcases mul_eq_zero.mp ((mul_eq_zero.mp poly).resolve_right pos) with neg | real
  · right
    have H : c= -1 := by linarith
    rw [H] at same
    exact ⟨H, by linarith⟩
  · left
    have H : c=3/5 := by linarith
    rw [H] at same
    exact ⟨H, by linarith⟩

#print axioms facing
end Crossing.Hinge
