import Mathlib.Tactic

/-! A comparison of three recoil bins, independent of a common energy zero.
The hypotheses concern receiver work above a matched zero kick. Signed
momenta in each pair have the same absolute magnitude. -/

namespace ReciprocalSeam.SevenRecoil

/-- A sharp rest line with nonzero first momentum has these kinetic readings
on an equally spaced momentum ruler, with its own positive conversion. -/
structure Shell (A B C : ℝ) : Prop where
  positive : 0 < A
  second : 0 ≤ B
  third : 0 ≤ C
  law : ∃ R : ℝ, 0 ≤ R ∧ B^2 + 2*R*B = 4*(A^2 + 2*R*A) ∧
    C^2 + 2*R*C = 9*(A^2 + 2*R*A)

theorem from_measurements {A B C R p : ℝ} (r : 0 ≤ R) (p0 : 0 < p)
    (x : 0 ≤ A) (y : 0 ≤ B) (z : 0 ≤ C)
    (s1 : (R+A)^2 = R^2 + p^2)
    (s2 : (R+B)^2 = R^2 + (2*p)^2)
    (s3 : (R+C)^2 = R^2 + (3*p)^2) : Shell A B C := by
  have pos : 0 < A := by
    by_contra! h
    have a : A = 0 := by linarith
    subst A
    nlinarith [sq_pos_of_pos p0]
  exact ⟨pos,y,z,R,r,by nlinarith,by nlinarith⟩

/-- Equal positive gains at one common momentum require equal rest energies. -/
theorem equal_recoil {R S p K : ℝ} (k : 0 < K)
    (x : (R+K)^2 = R^2 + p^2) (y : (S+K)^2 = S^2 + p^2) : R = S := by
  exact mul_right_cancel₀ k.ne' (show R*K = S*K by nlinarith)

/-- Scaled polynomial left after eliminating the rest energy. -/
private theorem margin {A B : ℝ} (x : 0 < A) (y : 2*A ≤ B) :
    0 < 6*B^3 - 47*A*B^2 + 115*A^2*B - 80*A^3 := by
  by_cases h : B ≤ 3*A
  · have u : 0 ≤ 6*B-11*A := by linarith
    have v : 0 < 19*A-5*B := by linarith
    calc
      0 < (6*B-11*A)*(B-3*A)^2 + A^2*(19*A-5*B) := by positivity
      _ = _ := by ring
  · have u : 0 < B-3*A := by linarith
    calc
      0 < 6*(B-3*A)^3 + A*((14*(B-3*A)-5*A)^2 + 87*A^2)/28 := by positivity
      _ = _ := by ring

/-- The three gains of every positive shell satisfy a strict linear inequality. -/
theorem shell_margin {A B C : ℝ} (s : Shell A B C) : 0 < C - 3*B + 4*A := by
  obtain ⟨x,y,z,R,r,e,f⟩ := s
  have lo : 2*A ≤ B := by
    by_contra! h
    nlinarith [mul_pos (show 0 < 2*A-B by linarith) (show 0 < 2*A+B by linarith),
      mul_nonneg r (show 0 ≤ 8*A-2*B by linarith)]
  have hi : 0 < 4*A-B := by
    by_contra! h
    nlinarith [mul_nonneg r (show 0 ≤ B-4*A by linarith),
      mul_nonneg (show 0 ≤ B-4*A by linarith) (show 0 ≤ B+4*A by linarith)]
  have id : (4*A-B)*(C-(3*B-4*A))*(C+(3*B-4*A)+2*R)
      = 6*B^3 - 47*A*B^2 + 115*A^2*B - 80*A^3 := by
    linear_combination (-13*A+3*B)*e + (4*A-B)*f
  have h := margin x lo
  rw [← id] at h
  have v : 0 < C+(3*B-4*A)+2*R := by linarith
  have g := pos_of_mul_pos_left h v.le
  linarith [pos_of_mul_pos_right g hi.le]

/-- Bounds on the positive root a = 2 cos(2π/7) suffice for the signs. -/
def residual (a A B C : ℝ) := C - (a^2+a)*B + (a^2+2*a)*A

theorem shell_sign {a A B C : ℝ} (lo : (31:ℝ)/25 < a) (hi : a < (5:ℝ)/4)
    (s : Shell A B C) : 0 < residual a A B C := by
  have u : 0 < a^2+2*a-4 := by nlinarith
  have v : 0 < 3-(a^2+a) := by nlinarith
  unfold residual
  nlinarith [shell_margin s,mul_pos s.positive u,mul_nonneg s.second v.le]

/-- A common sign holds for an undistinguished sum of lines. -/
theorem shell_sum {ι : Type*} {a : ℝ} (t : Finset ι) (nonempty : t.Nonempty)
    (A B C : ι → ℝ) (lo : (31:ℝ)/25 < a) (hi : a < (5:ℝ)/4)
    (s : ∀ i ∈ t, Shell (A i) (B i) (C i)) :
    0 < residual a (∑ i ∈ t, A i) (∑ i ∈ t, B i) (∑ i ∈ t, C i) := by
  have h := Finset.sum_pos (s := t) (f := fun i => residual a (A i) (B i) (C i))
    (fun i hi' => shell_sign lo hi (s i hi')) nonempty
  simpa [residual, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum] using h

/-- Signed means for one-slot and two-slot matrix elements, with any real
aggregate coefficients. The identically vanishing residual is incompatible
with the positive sum above. -/
theorem two_ranges {a : ℝ} (root : a^3+a^2-2*a-1 = 0) (u v : ℝ) :
    let x := 1-a/2
    let y := 2-a^2/2
    let z := (1+a+a^2)/2
    residual a (u*x+v*y) (u*y+v*z) (u*z+v*x) = 0 := by
  dsimp [residual]
  linear_combination ((a-1)/2*u - (a+1)*v)*root

/-- Fit bins one and two with a free rest energy R and squared momentum P
on the unit-gain one-slot experiment. Bin three has an exact signed error. -/
theorem held_bin {a : ℝ} (root : a^3+a^2-2*a-1 = 0) :
    let x := 1-a/2
    let y := 2-a^2/2
    let z := (1+a+a^2)/2
    let R := a^2/4+a
    let P := a/2+3/4
    x^2+2*R*x = P ∧ y^2+2*R*y = 4*P ∧ z^2+2*R*z-9*P = 7*(a^2-3)/4 := by
  dsimp
  exact ⟨by linear_combination -root / 4, by linear_combination -root,
    by linear_combination (2*a+5)/4*root⟩

end ReciprocalSeam.SevenRecoil
