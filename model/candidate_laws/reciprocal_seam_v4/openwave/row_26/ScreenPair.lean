import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Algebra of a calibrated complex screen reading in common width units.
The response model, timing and six anchor readings are inputs.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ScreenPair.lean -/

namespace ReciprocalSeam.ScreenPair

noncomputable section

/-- The measured inverse squared ratio, with A and B the two attenuations. -/
def product (s : ℂ) (A B : ℝ) : ℂ :=
  1 + (((A + B : ℝ) : ℂ) + ((A * B : ℝ) : ℂ) * s) * s

/-- Removing the common nonzero s leaves a real intercept and real slope.
The imaginary channel separates them even at a purely imaginary s. -/
theorem coefficients {s : ℂ} (ht : s.im ≠ 0) {A B C D : ℝ}
    (hr : (product s A B).re = (product s C D).re)
    (hi : (product s A B).im = (product s C D).im) :
    A + B = C + D ∧ A * B = C * D := by
  have hs : s ≠ 0 := fun h => ht (by rw [h]; rfl)
  have eq : product s A B = product s C D := Complex.ext hr hi
  unfold product at eq
  have h := mul_right_cancel₀ hs (add_left_cancel eq)
  have him := congrArg Complex.im h
  simp [Complex.mul_im] at him
  have hp := him.resolve_right ht
  rw [hp] at h
  exact ⟨Complex.ofReal_injective (add_right_cancel h), hp⟩

def attenuation (u : ℝ) := (1 + u)⁻¹

private theorem recover {u v : ℝ} (h : attenuation u = attenuation v) : u = v :=
  add_left_cancel (inv_inj.mp h)

/-- This injectivity holds in particular for nonnegative squared lengths.
It does not assign a name to either screen. -/
theorem timedPair {s : ℂ} (ht : s.im ≠ 0) {u v x y : ℝ}
    (hr : (product s (attenuation u) (attenuation v)).re =
          (product s (attenuation x) (attenuation y)).re)
    (hi : (product s (attenuation u) (attenuation v)).im =
          (product s (attenuation x) (attenuation y)).im) :
    (u = x ∧ v = y) ∨ (u = y ∧ v = x) := by
  obtain ⟨hs, hp⟩ := coefficients ht hr hi
  have hz : (attenuation u - attenuation x) * (attenuation u - attenuation y) = 0 := by
    linarith only [congrArg (fun z => attenuation u * z) hs, hp]
  rcases mul_eq_zero.mp hz with h | h
  · have hx := sub_eq_zero.mp h
    exact Or.inl ⟨recover hx, recover (by linarith only [hs, hx])⟩
  · have hy := sub_eq_zero.mp h
    exact Or.inr ⟨recover hy, recover (by linarith only [hs, hy])⟩

/-- The swap-independent inputs to the anchor reconstruction. -/
theorem moments {u v x y : ℝ} (h : (u = x ∧ v = y) ∨ (u = y ∧ v = x)) :
    (u+v)/2 = (x+y)/2 ∧ ((u-v)/2)^2 = ((x-y)/2)^2 := by
  rcases h with ⟨rfl,rfl⟩ | ⟨rfl,rfl⟩ <;> constructor <;> ring

/-- The six independent entries of the symmetric half-difference matrix. -/
structure Form where
  h11 : ℝ
  h22 : ℝ
  h33 : ℝ
  h12 : ℝ
  h13 : ℝ
  h23 : ℝ

def Form.eval (H : Form) (x y z : ℝ) :=
  H.h11*x^2 + H.h22*y^2 + H.h33*z^2 +
    2*(H.h12*x*y + H.h13*x*z + H.h23*y*z)

/-- The exceptional sixth direction leaves only a global sign, equivalent
to exchanging the two entire forms about their common mean. -/
theorem anchors (H : Form) (c : ℝ)
    (h1 : H.eval 1 0 0 = 0) (h2 : H.eval 0 1 0 = 0) (h3 : H.eval 0 0 1 = 0)
    (h12 : H.eval 1 (-1) 0 = 0) (h13 : H.eval 1 0 (-1) = 0)
    (h23 : (H.eval 0 1 (-1))^2 = 4*c^2) :
    H = ⟨0,0,0,0,0,c⟩ ∨ H = ⟨0,0,0,0,0,-c⟩ := by
  rcases H with ⟨a,b,d,e,f,g⟩
  simp [Form.eval] at h1 h2 h3 h12 h13 h23
  subst a b d
  have he : e = 0 := by linarith only [h12]
  have hf : f = 0 := by linarith only [h13]
  subst e f
  have hg : (g-c)*(g+c) = 0 := by linarith only [h23]
  rcases mul_eq_zero.mp hg with h | h
  · left
    rw [sub_eq_zero.mp h]
  · right
    rw [eq_neg_of_add_eq_zero_left h]

assert_no_sorry coefficients
assert_no_sorry timedPair
assert_no_sorry moments
assert_no_sorry anchors

end
end ReciprocalSeam.ScreenPair
