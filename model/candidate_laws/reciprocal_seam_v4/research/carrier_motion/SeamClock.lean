import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.SeamClock

/-- In one eigendirection of the symmetric split, a displacement and
a phase pulse see consecutive differences of the same sequence. -/
theorem transfer (p q : ℕ → ℝ) (s : ℝ)
    (p₀ : p 0 = 1) (p₁ : p 1 = 1-s) (q₀ : q 0 = 0) (q₁ : q 1 = 1)
    (hp : ∀ n, p (n+2) = (2-s)*p (n+1)-p n)
    (hq : ∀ n, q (n+2) = (2-s)*q (n+1)-q n)
    (j : ℕ) : p j - p (j+1) = s*q (j+1) := by
  have aux : ∀ n, p n = q (n+1) - q n ∧ p (n+1) = q (n+2) - q (n+1) := by
    intro n
    induction n with
    | zero =>
      change p 0 = q 1 - q 0 ∧ p 1 = q (0+2) - q 1
      rw [hq 0, p₀, p₁, q₀, q₁]
      constructor <;> ring
    | succ n ih =>
      refine ⟨ih.2, ?_⟩
      change p (n+2) = q (n+1+2) - q (n+2)
      rw [hp n, ih.2, ih.1, hq (n+1)]
      linarith [hq n]
  rw [(aux j).1, (aux j).2, hq j]
  ring

/-- Apply the transfer with s=h^2 d, where d is the corresponding
incidence eigenvalue. The sign is for U=exp(i t E). -/
theorem phase (h κ d χ t x q : ℝ)
    (price : 2*κ*χ = h) (loss : x = h^2*d*q) :
    2*χ*(t*h*κ*d*q)=t*x := by
  rw [loss]
  calc
    _ = t*h*d*q*(2*κ*χ) := by ring
    _ = _ := by rw [price]; ring

theorem identify (x r t χ : ℝ) (hr : r ≠ 0) (link : 2*χ*r=t*x) :
    χ=t*x/(2*r) := by
  apply (eq_div_iff (by exact mul_ne_zero (by norm_num) hr)).mpr
  linarith

/-- Eliminate the unknown strength and phase between the two tours. -/
theorem match_tours (x y a b t χ : ℝ) (ht : t ≠ 0)
    (first : 2*χ*a=t*x) (other : 2*χ*b=t*y) :
    x*b=y*a := by
  apply mul_left_cancel₀ ht
  rw [← mul_assoc, ← mul_assoc, ← first, ← other]
  ring

/-- A vanishing first and second lap readout leaves only the new
composite term in the delayed phase pulse. -/
theorem delayed (r z χ t : ℝ) (hχ : χ ≠ 0)
    (link : 2*χ*r=t*(0-z/81)) : r= -(t*z)/(162*χ) := by
  apply (eq_div_iff (by exact mul_ne_zero (by norm_num) hχ)).mpr
  linarith

theorem interval_count (n χ : ℝ) (hχ : χ ≠ 0) :
    (n*χ)/χ=n := by field_simp

assert_no_sorry transfer
assert_no_sorry phase
assert_no_sorry identify
assert_no_sorry match_tours
assert_no_sorry delayed
assert_no_sorry interval_count

end ReciprocalSeamV4.SeamClock
