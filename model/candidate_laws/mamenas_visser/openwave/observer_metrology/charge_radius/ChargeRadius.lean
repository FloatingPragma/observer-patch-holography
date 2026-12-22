import Mathlib.Tactic

namespace OPH.MamenasVisser.ChargeRadius

/-- Recombining a complex transmission x + i y with a unit bypass measures
    its signed real part, including rejected probes in the denominator. -/
theorem signed_bypass (x y : ℝ) :
    ((1+x)^2 + y^2)/4 - ((1-x)^2 + y^2)/4 = x := by ring

/-- Opposite signs have identical direct forward intensity. -/
theorem intensity_sign (x y : ℝ) : (-x)^2+(-y)^2=x^2+y^2 := by ring

/-- Equal orientational form factors on the three sites cancel on a neutral face. -/
theorem common_shell (f : ℝ) : 2*f/3 - f/3 - f/3 = 0 := by ring

/-- For an equilateral triangle of unit side, barycentric coordinates
    assign squared distance (1+sum(w^2))/2-wᵢ to vertex i. -/
noncomputable def d2 (x y z t : ℝ) : ℝ := (1+x^2+y^2+z^2)/2-t

theorem neutral_radius (x y z : ℝ) (h : x+y+z=1) :
    (2*d2 x y z x - d2 x y z y - d2 x y z z)/3 = 1/3-x := by
  dsimp [d2]
  linear_combination h/3

theorem charged_radius (x y z : ℝ) (h : x+y+z=1) :
    (-d2 x y z x + 2*d2 x y z y + 2*d2 x y z z)/3 =
      x+(x^2+y^2+z^2)/2-1/6 := by
  dsimp [d2]
  linear_combination -(2/3)*h

/-- Equal pairwise averages on an equilateral face remove every cross term
    from its averaged intensity on the charged 011 source. -/
theorem charged_intensity (pair : ℝ) :
    ((2/3:ℝ)^2 + (2/3:ℝ)^2 + (-1/3:ℝ)^2) +
    2*pair*((2/3:ℝ)*(2/3) + 2*(2/3:ℝ)*(-1/3)) = 1 := by ring

/-- Common-orientation double detections exceed independent ones by a variance. -/
theorem shared_two_clicks {ι : Type*} [Fintype ι] (w p : ι → ℝ) (m : ℝ)
    (hw : ∑ i, w i = 1) (hm : ∑ i, w i*p i = m) :
    (∑ i, w i*(p i-m)^2) = (∑ i, w i*(p i)^2) - m^2 := by
  have expand (i : ι) :
      w i*(p i-m)^2 = w i*(p i)^2 - (w i*p i)*(2*m) + w i*m^2 := by ring
  simp_rw [expand]
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.sum_mul, ← Finset.sum_mul, hw, hm]
  ring

end OPH.MamenasVisser.ChargeRadius
