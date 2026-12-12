import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Scalar part of the capacitor and echo test. Inputs from the null Ricci
identities and the radial integrals are derived in the accompanying note.
G is the inverse-radius weighted mean of q/U, h the outer squared lapse,
d = b/a - 1, z = x/b and m the normalized work-duration product.
-/
namespace ReciprocalSeam.RecordBall.Capacitor
set_option autoImplicit false

theorem envelope {G h d z f : ℝ}
    (ge : 1 ≤ G) (h0 : 0 ≤ h) (h1 : h ≤ 1) (d0 : 0 ≤ d)
    (z0 : 0 ≤ z) (z1 : z ≤ 1)
    (integrated : f ≤ z^2*h + G*(1-z^2) + 2*G*(G-1)*z*d) :
    f ≤ G^2*(1-z^2+z^2*h) - G*(G-1)*(h-2*d) := by
  have g : 0 ≤ G := by linarith
  have gap : 0 ≤ (G-1)*(z^2*h + G*(1-z^2)*(1-h) + 2*G*(1-z)*d) :=
    mul_nonneg (sub_nonneg.mpr ge)
      (add_nonneg (add_nonneg (mul_nonneg (sq_nonneg _) h0)
        (mul_nonneg (mul_nonneg g (by nlinarith)) (sub_nonneg.mpr h1)))
        (mul_nonneg (mul_nonneg (mul_nonneg (by norm_num) g) (sub_nonneg.mpr z1)) d0))
  linarith only [integrated, gap]

/-- m ≤ M with M close to one. The estimate controls the scale
factor G. It need not bound pointwise curvature in the interior. -/
theorem bound {G c m M : ℝ} (ge : 1 ≤ G) (c1 : c ≤ 1)
    (product : G ≤ m * (G-(G-1)*c)) (upper : m ≤ M)
    (den : 0 < 1-M+M*c) : G ≤ M*c/(1-M+M*c) := by
  have pos : 0 ≤ G-(G-1)*c := by nlinarith
  apply (le_div_iff₀ den).mpr
  linarith only [product, mul_le_mul_of_nonneg_right upper pos]

theorem threshold {G c m : ℝ} (ge : 1 ≤ G) (c0 : 0 < c) (c1 : c ≤ 1)
    (product : G ≤ m * (G-(G-1)*c)) (upper : m ≤ 1) : G = 1 ∧ m = 1 := by
  have u := bound ge c1 product upper (by linarith)
  rw [sub_self, zero_add, one_mul, div_self c0.ne'] at u
  have e := le_antisymm u ge
  rw [e] at product
  exact ⟨e, le_antisymm upper (by linarith)⟩

assert_no_sorry envelope
assert_no_sorry bound
assert_no_sorry threshold
end ReciprocalSeam.RecordBall.Capacitor
