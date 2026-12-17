import Ray

/-! Finite angle-averaged cone clock inference.
    The clock-to-curvature calibration is an explicit geometric input. -/

namespace V5Common.Cone

open OPH.EinsteinBranch
noncomputable section

def tr (B : Mat 3) : ℝ := -B 0 0 + B 1 1 + B 2 2 + B 3 3

def reverse (B : Mat 3) : Mat 3 :=
  fun i j => B i j - tr B / 2 * eta 3 i j

theorem twice (B : Mat 3) : reverse (reverse B) = B := by
  have h : tr (reverse B) = -tr B := by
    simp [tr, reverse, eta]
    ring
  funext i j
  change reverse B i j - tr (reverse B)/2 * eta 3 i j = B i j
  rw [h]
  unfold reverse
  ring

/-- Ten clock intercepts determine the Einstein variation at the pole.
    S denotes the independently weighed source with coupling included. -/
theorem einstein (R S : Mat 3) (symR : ∀ i j, R i j = R j i)
    (symS : ∀ i j, S i j = S j i) (H : Fin 10 → ℝ)
    (metric : ∀ i, 6 * H i = quadOf R (Window.directions i))
    (comparison : ∀ i, 6 * H i = quadOf (reverse S) (Window.directions i)) :
    reverse R = S := by
  let A : Mat 3 := fun i j => R i j - 1 * reverse S i j
  have sym : ∀ i j, A i j = A j i := by
    intro i j
    unfold A reverse
    rw [symR i j, symS i j, eta_symm i j]
  have diff : ∀ i, |quadOf A (Window.directions i)| ≤ 0 := by
    intro i
    unfold A
    rw [quadOf_sub_smul, one_mul, ← metric i, ← comparison i, sub_self, abs_zero]
  have eq : R = reverse S := by
    funext i j
    have z := Window.bound A sym 0 le_rfl diff i j
    rw [mul_zero] at z
    have u := abs_nonpos_iff.mp z
    exact sub_eq_zero.mp (by simpa only [A, one_mul] using u)
  rw [eq, twice]

/-- Opposite tilts eliminate time-space cross terms without isotropy. -/
theorem pressure (S : Mat 3) (q : Fin 10 → ℝ)
    (measured : ∀ i, q i = quadOf S (Window.directions i)) :
    reverse S 0 0 =
      (4/9) * (q 1+q 2+q 3+q 4+q 5+q 6) - (11/3)*q 0 := by
  simp [measured, reverse, tr, eta, Window.directions, quadOf, bilinOf, Fin.sum_univ_succ]
  ring

theorem mixture (S : Mat 3) (q : Fin 10 → ℝ) {scale : ℝ}
    (pos : 0 < scale)
    (measured : ∀ i, q i = quadOf S (Window.directions i))
    (rest : q 0 = 0)
    (tilts : q 1+q 2+q 3+q 4+q 5+q 6 = 6 * (9/16)*scale) :
    0 < reverse S 0 0 := by
  rw [pressure S q measured, rest, tilts]
  linarith

/-- A change in the label of an areal sphere drops out of the reading. -/
theorem shift (r c dN dA shift : ℝ) (hc : 0 < c) :
    2*c*(dN - r*shift/c) + (dA + 2*r*shift) = 2*c*dN + dA := by
  field_simp
  ring

theorem affine (x y intercept slope : ℝ) (h : x < y) :
    (y*(intercept + x*slope) - x*(intercept + y*slope))/(y-x) = intercept := by
  apply (div_eq_iff (sub_pos.mpr h).ne').mpr
  ring

assert_no_sorry twice
assert_no_sorry einstein
assert_no_sorry pressure
assert_no_sorry mixture
assert_no_sorry shift
assert_no_sorry affine
#print axioms einstein
#print axioms pressure
#print axioms mixture
#print axioms shift
#print axioms affine

end
end V5Common.Cone
