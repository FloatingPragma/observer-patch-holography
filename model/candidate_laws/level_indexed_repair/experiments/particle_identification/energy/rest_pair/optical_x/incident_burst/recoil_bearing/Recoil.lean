import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OpticalRecoil

/-- Positive rest mass leaves a strictly positive light-cone component. -/
theorem remaining_minus {m E z transverseSq : ℝ} (hm : 0 < m) (hE : 0 ≤ E)
    (ht : 0 ≤ transverseSq) (shell : E^2 = m^2 + z^2 + transverseSq) :
    0 < E-z := by
  by_contra! h
  have hz : E ≤ z := by linarith
  have hzz := mul_nonneg (sub_nonneg.mpr hz) (add_nonneg (hE.trans hz) hE)
  nlinarith only [shell, hzz, mul_pos hm hm, ht]

/-- S is the sum of the energies of any number of collinear massless
inputs. W and J are the supplied energy and forward momentum from the guide.
The side ray has forward projection -g*side and the return is reversed.
Other outgoing products may carry any nonnegative E-pz. -/
theorem outgoing_bound {M S W J back side g E z restEnergy restZ m transverseSq : ℝ}
    (hm : 0 < m) (hE : 0 ≤ E) (ht : 0 ≤ transverseSq)
    (shell : E^2 = m^2 + z^2 + transverseSq) (causal : restZ ≤ restEnergy)
    (energy : M + S + W = back + side + E + restEnergy)
    (forward : S + J = -back - g*side + z + restZ) :
    2*back + (1+g)*side < M + W - J := by
  have pos := remaining_minus hm hE ht shell
  linarith

/-- A reciprocal massless ray alone costs twice its energy regardless of the
side bearing. Any further future-directed product adds a nonnegative cost. -/
theorem back_only {M e side g net : ℝ} (nonnegative : 0 ≤ side) (angle : -1 ≤ g)
    (h : 2*e + (1+g)*side < M+net) : 2*e < M+net := by
  have h₁ : 0 ≤ 1+g := by linarith
  linarith [mul_nonneg h₁ nonnegative]

/-- Measured wider work bearing, if it transfers to the rays. -/
theorem equal_wide {M e : ℝ}
    (h : 2*e + (1+(4:ℝ)/13)*e < M) : e < 13*M/43 := by
  linarith

end OpticalRecoil
