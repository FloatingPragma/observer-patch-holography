import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Finite algebra of the three-section test. Geometry, affine normalization,
the Gauss integral, and the observer map are hypotheses of the calculation. -/

namespace VacuumFront

/-- Determinant of the two-dimensional transverse Jacobi map I + sB
when the optical tidal operator vanishes along the generator. -/
theorem jacobi (p q r s : ℝ) :
    (1+s*p)*(1+s*r) - (s*q)^2 = 1 + s*(p+r) + s^2*(p*r-q^2) := by
  ring

/-- B = [[p,q],[q,r]] is the null shape and U = [[a,b],[b,c]]
the timelike shape. The spacelike shape is B-U. -/
theorem gauss {a b c p q r K X : ℝ}
    (eq : K = X + ((p-a)*(r-c)-(q-b)^2) - (a*c-b^2)) :
    p*r-q^2 = K-X + (c*p+a*r-2*b*q) := by
  linarith only [eq]

/-- On the initial cut U = hI suffices. No orientation of the spatial
normal was chosen in writing the quadratic determinant of B-U. -/
theorem umbilic {h p q r K κ : ℝ}
    (eq : K = κ + ((p-h)*(r-h)-q^2) - h^2) :
    p*r-q^2 = K-κ + h*(p+r) := by
  linarith only [eq]

def area (A L D s : ℝ) : ℝ := A + s*L + s^2*D

/-- The two advances can have either sign and need not be equal in magnitude.
The value A at the launch cut is the third reading. -/
theorem distinct_cuts {A L D s t : ℝ}
    (hs : s ≠ 0) (ht : t ≠ 0) (hst : s ≠ t)
    (first : area A L D s = A) (second : area A L D t = A) :
    L = 0 ∧ D = 0 := by
  unfold area at first second
  have a : s*(L+s*D) = 0 := by linarith only [first]
  have b : t*(L+t*D) = 0 := by linarith only [second]
  have u := (mul_eq_zero.mp a).resolve_left hs
  have v := (mul_eq_zero.mp b).resolve_left ht
  have z : (s-t)*D = 0 := by linarith only [u, v]
  have d := (mul_eq_zero.mp z).resolve_left (sub_ne_zero.mpr hst)
  rw [d] at u
  exact ⟨by simpa using u, d⟩

/-- B denotes the intrinsic curvature integral, 4π on the sphere.
The signed residual R includes the integrated shape and Weyl corrections.
A common unknown nonzero reading gain cancels for an exact equality. -/
theorem three_cuts {Λ A L D B R h g s t : ℝ}
    (geometry : D = B - Λ*A/3 + h*L + R)
    (gain : g ≠ 0) (hs : s ≠ 0) (ht : t ≠ 0) (hst : s ≠ t)
    (first : g*area A L D s = g*A) (second : g*area A L D t = g*A) :
    Λ*A = 3*(B+R) := by
  obtain ⟨l,d⟩ := distinct_cuts hs ht hst
    (mul_left_cancel₀ gain first) (mul_left_cancel₀ gain second)
  rw [l,d] at geometry
  linarith

/-- A strict peak constrains the strength without knowing either positive
advance, when the timelike expansion h on the initial cut is nonnegative. -/
theorem peak {Λ A L D B R h s t : ℝ}
    (geometry : D = B - Λ*A/3 + h*L + R)
    (hh : 0 ≤ h) (hs : 0 < s) (hst : s < t)
    (rise : A < area A L D s) (fall : area A L D t < area A L D s) :
    3*(B+R) < Λ*A := by
  have hslope : 0 < L+s*D := by
    apply pos_of_mul_pos_right _ hs.le
    unfold area at rise
    linarith only [rise]
  have neg : L+(s+t)*D < 0 := by
    by_contra! h
    have hp := mul_nonneg (sub_nonneg.mpr hst.le) h
    unfold area at fall
    linarith only [hp, fall]
  have hd : D < 0 := by
    by_contra! hd
    linarith only [hslope, neg, mul_nonneg (lt_trans hs hst).le hd]
  have hl : 0 < L := by linarith only [hslope, mul_neg_of_pos_of_neg hs hd]
  linarith only [geometry, hd, mul_nonneg hh hl.le]

/-- A quadratic sequence at four equally spaced advances has no third
difference. The spacing itself can be unknown. -/
theorem fourth {A L D u v : ℝ} :
    area A L D (u+3*v) - 3*area A L D (u+2*v)
      + 3*area A L D (u+v) - area A L D u = 0 := by
  unfold area
  ring

/-- The four recovered first-response weights on the registered chart. -/
theorem failed_fourth :
    (161/6 : ℝ) - 3*(265/6) + 3*(233/6) - 43/2 = -32/3 := by
  norm_num

/-- If a screen contains at least 162 times the area of the first
contact group, a peak cannot give the whole-screen vacuum product.
The inequality on the group area is an observed conditional input. -/
theorem survey_peak {Λ A L D B h s t W : ℝ}
    (geometry : D = B - Λ*A/3 + h*L)
    (hh : 0 ≤ h) (hs : 0 < s) (hst : s < t)
    (rise : A < area A L D s) (fall : area A L D t < area A L D s)
    (pos : 0 < A) (curv : 0 < B) (survey : 162*A ≤ W) :
    162*(3*B) < Λ*W := by
  have hpeak : 3*(B+0) < Λ*A :=
    peak (R := 0) (by linarith only [geometry]) hh hs hst rise fall
  have hΛ : 0 < Λ :=
    pos_of_mul_pos_left (by linarith only [curv, hpeak] : 0 < Λ*A) pos.le
  linarith only [hpeak, mul_le_mul_of_nonneg_left survey hΛ.le]

assert_no_sorry survey_peak
assert_no_sorry jacobi
assert_no_sorry gauss
assert_no_sorry umbilic
assert_no_sorry distinct_cuts
assert_no_sorry three_cuts
assert_no_sorry peak
assert_no_sorry fourth
assert_no_sorry failed_fourth

end VacuumFront
