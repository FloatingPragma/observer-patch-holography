import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ThreePortTrain

/-- A support bound for momentum at one independently calibrated energy.
E and e belong to the same mass shell, in units c = 1. -/
theorem shell_support {E e p q m : ℝ} (hE : 0 ≤ E) (he : 0 ≤ e)
    (hp : 0 ≤ p) (hq : 0 ≤ q) (a : E^2 = p^2 + m^2)
    (b : e^2 = q^2 + m^2) : p*q + m^2 ≤ E*e := by
  have eq : (E*e)^2 - (p*q + m^2)^2 = m^2*(p-q)^2 := calc
    _ = E^2*e^2-(p*q+m^2)^2 := by ring
    _ = _ := by rw [a,b]; ring
  have ha := mul_nonneg hE he
  have hb : 0 ≤ p*q+m^2 := add_nonneg (mul_nonneg hp hq) (sq_nonneg _)
  by_contra! hn
  have hx := mul_pos (sub_pos.mpr hn) (add_pos_of_pos_of_nonneg (lt_of_le_of_lt ha hn) ha)
  nlinarith only [eq, hx, mul_nonneg (sq_nonneg m) (sq_nonneg (p-q))]

/-- Three collinear inputs, reciprocal alignment within signed projection
factor C on exit 1, unrestricted other bearings, total output energy excess
at most d. I is momentum gained outside the three output probes, projected
along incidence. The result applies also to a massive projectile. -/
theorem missing_forward_impulse {E p m e₁ e₂ e₃ q₁ q₂ q₃ z₁ z₂ z₃ C d I : ℝ}
    (hE : 0 ≤ E) (hp : 0 < p) (a : E^2 = p^2 + m^2)
    (e1 : 0 ≤ e₁) (e2 : 0 ≤ e₂) (e3 : 0 ≤ e₃)
    (q1 : 0 ≤ q₁) (q2 : 0 ≤ q₂) (q3 : 0 ≤ q₃)
    (b1 : e₁^2 = q₁^2 + m^2) (b2 : e₂^2 = q₂^2 + m^2)
    (b3 : e₃^2 = q₃^2 + m^2) (budget : e₁+e₂+e₃ ≤ 3*E+d)
    (reverse : z₁ ≤ -C*q₁) (other2 : z₂ ≤ q₂) (other3 : z₃ ≤ q₃)
    (balance : I = 3*p-(z₁+z₂+z₃)) :
    p * ((1+C)*q₁-I) ≤ E*d := by
  have projection : z₁+z₂+z₃ ≤ q₂+q₃-C*q₁ := by linarith
  have bound := mul_le_mul_of_nonneg_left budget hE
  have projected := mul_le_mul_of_nonneg_left projection hp.le
  rw [balance]
  nlinarith only [a,bound,projected,shell_support hE e1 hp.le q1 a b1,
    shell_support hE e2 hp.le q2 a b2,shell_support hE e3 hp.le q3 a b3]

/-- If the closed momentum budget leaves a known lower bound K for target
momentum, an independently bounded kinetic energy gives a rest-mass test. -/
theorem target_mass_bound {M T Tmax K k : ℝ}
    (mass : 0 ≤ M) (gain : 0 ≤ T) (cap : T ≤ Tmax)
    (pos : 0 ≤ K) (residual : K ≤ k)
    (shell : (M+T)^2=M^2+k^2) :
    K^2 - Tmax^2 ≤ 2*Tmax*M := by
  have m := mul_nonneg mass (sub_nonneg.mpr cap)
  have t := mul_nonneg (sub_nonneg.mpr cap) (add_nonneg (gain.trans cap) gain)
  have h := mul_nonneg (sub_nonneg.mpr residual) (add_nonneg (pos.trans residual) pos)
  nlinarith only [shell,m,t,h]

end ThreePortTrain
