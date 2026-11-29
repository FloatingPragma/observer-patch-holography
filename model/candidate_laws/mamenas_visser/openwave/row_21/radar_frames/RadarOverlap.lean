import Geometry.EventGermDisplacement

namespace OPH.MamenasVisser.RadarOverlap

open OPH.C1Lorentz

noncomputable section

/-- Null coordinates along the first spatial rod, with two transverse coordinates. -/
def point (u v y z : ℝ) : Herm2 := ((u + v) / 2, ![(v - u) / 2, y, z])

theorem radar_interval (u v y z : ℝ) : lorentzQ (point u v y z) = u*v - y^2 - z^2 := by
  simp [lorentzQ, point, spatialNormSq, Fin.sum_univ_succ]
  ring

/-- The measured null multipliers act on the longitudinal coordinates.
The transverse extension in this identity is a specified construction. -/
theorem preserve_iff (a b : ℝ) :
    (∀ u v y z : ℝ, lorentzQ (point (a*u) (b*v) y z) = lorentzQ (point u v y z)) ↔ a*b = 1 := by
  constructor
  · intro h
    simpa [radar_interval] using h 1 1 0 0
  · intro h u v y z
    simp only [radar_interval]
    calc (a * u) * (b * v) - y ^ 2 - z ^ 2 = (a*b)*(u*v) - y ^ 2 - z ^ 2 := by ring
         _ = _ := by rw [h, one_mul]

/-- Between consecutive common meetings each coordinate has its own
positive pulse scaling. Cone order survives changes in the clock rate. -/
theorem cone_order_iff {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (u v : ℝ) :
    (0 ≤ a*u ∧ 0 ≤ b*v) ↔ (0 ≤ u ∧ 0 ≤ v) := by
  simp [ha, hb]

/-- The determinant equals one exactly when the separately read material
rate r has the required squared ratio at subfront slope β. -/
theorem clock_premise {β : ℝ} (r : ℝ) (lo : -1 < β) (hi : β < 1) :
    (r/(1-β))*(r/(1+β)) = 1 ↔ r^2 = 1-β^2 := by
  have ht : 0 < (1-β)*(1+β) := mul_pos (by linarith) (by linarith)
  rw [div_mul_div_comm, div_eq_iff ht.ne']
  constructor <;> intro h <;> nlinarith

/-- For two endpoints of a stationary source rod, use the *receiver's*
equal-time records to find its radar length in the receiver chart. -/
theorem simultaneous_rod (a b t l : ℝ) (simult : a*(t-l)+b*(t+l)=0) :
    (a+b)*((b*(t+l)-a*(t-l))/2) = 2*(a*b)*l := by
  linear_combination (b-a)/2 * simult

theorem reciprocal_contraction {a b : ℝ} (hab : a*b=1) (hs : a+b≠0) :
    (2/(a+b))^2 + ((b-a)/(a+b))^2 = 1 := by
  field_simp [hs]
  nlinarith

/-- The light-front implication on an authenticated path of the layered
seam protocol, with the signed address increment of each physical edge. -/
theorem route_bound (steps : List ℤ) (h : ∀ step ∈ steps, |step| ≤ 1) :
    |steps.sum| ≤ (steps.length : ℤ) := by
  induction steps with
  | nil => simp
  | cons s ss ih =>
    have head := h s (by simp)
    have tail := ih (fun x hx => h x (by simp [hx]))
    simp only [List.sum_cons, List.length_cons, Nat.cast_add, Nat.cast_one]
    exact (abs_add_le _ _).trans (by omega)

end
end OPH.MamenasVisser.RadarOverlap
