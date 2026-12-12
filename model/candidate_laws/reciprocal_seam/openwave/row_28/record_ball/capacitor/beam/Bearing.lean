import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
A local mark is represented by (x, y, -x-y), the radial projection by
(a, b, -a-b). The external inputs are the detector interpretation,
the full rank checked on the receipt, and the common angular momentum
law on a stationary spherical annulus.
-/
namespace ReciprocalSeam.Bearing
set_option autoImplicit false

def norm (a b : ℝ) : ℝ := a^2 + b^2 + (-a-b)^2

def coefficient (a b : ℝ) : ℝ := 3 * (a^2 - (-a-b)^2)

noncomputable def squareSine (a b x y : ℝ) : ℝ :=
  1 - norm a b / 2 - coefficient a b * x - coefficient b a * y

/-- The two coordinates in the receipt are x²/N - 1/3 and y²/N - 1/3.
Multiply by N to avoid division at an empty signal. -/
theorem projection (a b x y u v : ℝ)
    (hx : u * norm x y = x^2 - norm x y / 3)
    (hy : v * norm x y = y^2 - norm x y / 3) :
    norm x y * squareSine a b u v =
      norm x y - (a*x + b*y + (-a-b)*(-x-y))^2 := by
  unfold squareSine
  have h := congrArg (fun z : ℝ => coefficient a b * z) hx
  have k := congrArg (fun z : ℝ => coefficient b a * z) hy
  dsimp only at h k
  unfold coefficient norm at h k ⊢
  linarith only [h, k]

/-- Three equal absolute components in a zero-sum triple vanish. -/
theorem axis {a b : ℝ} (h : coefficient a b = 0) (k : coefficient b a = 0) :
    a = 0 ∧ b = 0 := by
  unfold coefficient at h k
  have ha : a^2 = b^2 := by linarith
  have hm : (a+b)^2 = a^2 := by linarith
  have hu : (a+b)^2 = 0 := by
    have e : (a-b)*(a+b) = 0 := by linarith
    rcases mul_eq_zero.mp e with t|t
    · have ab : a = b := by linarith
      subst b
      linarith
    · rw [t]
      norm_num
  constructor <;> nlinarith [sq_nonneg a, sq_nonneg b]

/-- Full column rank leaves only grazing rays for any positive squared-sine ratio. -/
theorem grazing (X Y U V : Fin 5 → ℝ)
    (rank : ∀ k m n p q : ℝ,
      (∀ j, k + m * X j + n * Y j + p * U j + q * V j = 0) →
      m = 0 ∧ n = 0 ∧ p = 0 ∧ q = 0)
    (a b c d D : ℝ) (pos : 0 < D)
    (law : ∀ j, squareSine c d (U j) (V j) = D * squareSine a b (X j) (Y j)) :
    ∀ j, squareSine a b (X j) (Y j) = 1 ∧ squareSine c d (U j) (V j) = 1 := by
  have h := rank (1 - norm c d/2 - D*(1 - norm a b/2))
    (D * coefficient a b) (D * coefficient b a)
    (-coefficient c d) (-coefficient d c) (by
      intro j
      have hj := law j
      unfold squareSine at hj
      linarith only [hj])
  obtain ⟨ha,hb⟩ := axis ((mul_eq_zero.mp h.1).resolve_left pos.ne')
    ((mul_eq_zero.mp h.2.1).resolve_left pos.ne')
  obtain ⟨hc,hd⟩ := axis (neg_eq_zero.mp h.2.2.1) (neg_eq_zero.mp h.2.2.2)
  intro j
  simp [ha,hb,hc,hd,squareSine,coefficient,norm]

assert_no_sorry projection
assert_no_sorry axis
assert_no_sorry grazing
end ReciprocalSeam.Bearing
