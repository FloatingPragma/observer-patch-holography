import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-! Finite comparisons of matched reports. The cone of each probe, the
clock alignment and the ability to vary the longitudinal split are hypotheses. -/
namespace ReciprocalSeamV4.PairedSpace

theorem cone (s w a b u v : ℝ) (hs : 0 < s) (ha : 0 < a) (hb : 0 < b) :
    (∃ r t : ℝ, 0 ≤ r ∧ 0 ≤ t ∧ u^2 ≤ s*r ∧ v^2 ≤ s*t ∧ a*r+b*t = w) ↔
    a*u^2+b*v^2 ≤ s*w := by
  constructor
  · rintro ⟨r, t, _, _, hr, ht, rfl⟩
    nlinarith [mul_le_mul_of_nonneg_left hr ha.le, mul_le_mul_of_nonneg_left ht hb.le]
  · intro h
    have hx : v^2 ≤ s*((w-a*(u^2/s))/b) := by
      rw [← mul_div_assoc]
      apply (le_div_iff₀ hb).2
      have he : s*(w-a*(u^2/s)) = s*w-a*u^2 := by
        field_simp
      linarith
    refine ⟨u^2/s, (w-a*(u^2/s))/b, div_nonneg (sq_nonneg _) hs.le, ?_, ?_, hx, ?_⟩
    · by_contra! hn
      exact (not_lt_of_ge ((sq_nonneg _).trans hx)) (mul_neg_of_pos_of_neg hs hn)
    · exact le_of_eq (by field_simp)
    · rw [mul_div_cancel₀ _ hb.ne']
      ring

theorem lengths (a b r u v : ℝ) (hab : a+b=1) (hr : r^2=a*b) :
    (a*u+b*v)^2+(r*(u-v))^2 = a*u^2+b*v^2 := by
  rw [mul_pow r, hr]
  linear_combination (a*u^2 + b*v^2) * hab

theorem shell (E P Q a b r k l : ℝ) (hab : a+b=1) (hr : r^2=a*b)
    (hq : E+P=Q) (he : a*b*Q*(E-P)=b*k^2+a*l^2)
    (hn : r ≠ 0) :
    E^2=P^2+(k+l)^2+((b*k-a*l)/r)^2 := by
  rw [div_pow]
  rw [add_comm (P^2+(k+l)^2)]
  apply sub_eq_iff_eq_add.mp
  apply (eq_div_iff (pow_ne_zero 2 hn)).mpr
  rw [hr]
  rw [← hq] at he
  linear_combination he - (b*k^2+a*l^2) * hab

theorem velocity (Q E P a b r u v k l : ℝ) (hr : r^2=a*b)
    (hk : k=a*Q*u) (hl : l=b*Q*v)
    (hq : E+P=Q) (he : E-P=Q*(a*u^2+b*v^2)) :
    Q*(1 + (a*u^2+b*v^2)) = 2*E ∧
    Q*(1 - (a*u^2+b*v^2)) = 2*P ∧
    Q*(a*u+b*v)=k+l ∧ Q*r*(u-v)*r=b*k-a*l := by
  refine ⟨by linarith, by linarith, ?_, ?_⟩
  · rw [hk, hl]
    ring
  · rw [hk, hl]
    linear_combination Q*(u-v)*hr

theorem guide (i j : ℝ) : (i^2+j^2-(i-j)^2)/2=i*j := by ring

/-- Any exterior receiver adds only an offset for a route through the same exit. -/
theorem exterior (i j a b : ℝ) : ((i+a)-(j+a))-((i+b)-(j+b))=0 := by ring

/-- A single Euclidean component of the three-branch inequality. -/
theorem tripod (x y z : ℝ) :
    (x-y)^2+(y-z)^2+(z-x)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x+y+z)]

/-- Two encodings with equal visible actions and corresponding updates give
equal visible actions after every finite input history. Include resource costs
and the continuation decision in the output when testing selection. -/
theorem recoding {A B I O : Type} (f : A → B) (a : A → I → A) (b : B → I → B)
    (outA : A → O) (outB : B → O)
    (step : ∀ x i, f (a x i) = b (f x) i) (same : ∀ x, outA x = outB (f x))
    (x : A) (inputs : List I) :
    outA (inputs.foldl a x) = outB (inputs.foldl b (f x)) := by
  induction inputs generalizing x with
  | nil => exact same x
  | cons i rest ih =>
    simp only [List.foldl_cons]
    rw [← step]
    exact ih (a x i)

assert_no_sorry exterior
assert_no_sorry tripod
assert_no_sorry recoding
assert_no_sorry cone
assert_no_sorry lengths
assert_no_sorry shell
assert_no_sorry velocity
assert_no_sorry guide

end ReciprocalSeamV4.PairedSpace
