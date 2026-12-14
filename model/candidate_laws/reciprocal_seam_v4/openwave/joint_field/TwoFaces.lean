import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring

/-! Scalar identities for the experimental joint step. The local update and
the shear are hypotheses. This file does not assume a microscopic ordering
for products of noncommuting records. -/

namespace ReciprocalSeam.JointField.TwoFaces

noncomputable section

variable {S F : Type*} [Fintype S] [Fintype F]

def curl (C : S → F → ℝ) (E : S → ℝ) (f : F) : ℝ := ∑ i, C i f * E i

def price (C : S → F → ℝ) (A : F → ℝ) (h : ℝ) (E : S → ℝ) (b : F → ℝ) : ℝ :=
  (∑ i, E i ^ 2) + ∑ f, (b f ^ 2 - h * b f * curl C E f) / A f

theorem freeFace (b h r : ℝ) :
    (b - h*r)^2 + h*(b - h*r)*r = b^2 - h*b*r := by ring

/-- Undo the magnetic shear in the outgoing price. The sign of the
mixed term reverses. The same raw face reading occurs on both sides. -/
theorem shear (C : S → F → ℝ) (A : F → ℝ) (h : ℝ) (x y : S → ℝ) (b : F → ℝ)
    (step : ∀ i, y i = x i + ∑ f, C i f * (h * b f / A f)) :
    price C A h y b = price C A (-h) x b := by
  have transfer : (∑ i, (y i ^ 2 - x i ^ 2)) =
      ∑ f, ((b f ^ 2 - -h * b f * curl C x f) / A f -
             (b f ^ 2 - h * b f * curl C y f) / A f) := by
    calc
      _ = ∑ i, ∑ f, C i f * (h * b f / A f) * (y i + x i) := by
        apply Finset.sum_congr rfl
        intro i _
        rw [← Finset.sum_mul, step i]
        ring
      _ = _ := by
        rw [Finset.sum_comm]
        apply Finset.sum_congr rfl
        intro f _
        calc
          _ = (h * b f / A f) * (curl C x f + curl C y f) := by
            rw [curl, curl, ← Finset.sum_add_distrib, Finset.mul_sum]
            apply Finset.sum_congr rfl
            intro i _
            ring
          _ = _ := by ring
  rw [Finset.sum_sub_distrib, Finset.sum_sub_distrib] at transfer
  rw [price, price, add_comm (∑ i, x i ^ 2)]
  exact sub_eq_sub_iff_add_eq_add.mp transfer

/-- The pre-shear electric output x differs from the input only on seam s.
Every other face has its free update. Areas are physical positive weights
in the application, though the algebra requires only common weights. -/
theorem localChange [DecidableEq F]
    (C : S → F → ℝ) (A : F → ℝ) (h : ℝ) (s : S) (left right : F)
    (E x y : S → ℝ) (b b' : F → ℝ)
    (electric : ∀ i, i ≠ s → x i = E i)
    (adjacent : ∀ f, f ∉ ({left, right} : Finset F) → C s f = 0)
    (free : ∀ f, f ∉ ({left, right} : Finset F) → b' f = b f - h * curl C E f)
    (step : ∀ i, y i = x i + ∑ f, C i f * (h * b' f / A f)) :
    price C A h y b' - price C A h E b =
      (x s ^ 2 - E s ^ 2) + ∑ f ∈ ({left, right} : Finset F),
        ((b' f ^ 2 + h * b' f * curl C x f) -
          (b f ^ 2 - h * b f * curl C E f)) / A f := by
  classical
  rw [shear C A h x y b' step, price, price, add_sub_add_comm,
    ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
  congr 1
  · apply Finset.sum_eq_single s
    · intro i _ ne
      rw [electric i ne, sub_self]
    · simp
  · simp only [neg_mul, sub_neg_eq_add, ← sub_div]
    symm
    apply Finset.sum_subset (Finset.subset_univ _)
    intro f _ away
    have fixed : curl C x f = curl C E f := by
      apply Finset.sum_congr rfl
      intro i _
      by_cases hi : i = s
      · rw [hi, adjacent f away, zero_mul, zero_mul]
      · rw [electric i hi]
    rw [fixed, free f away, freeFace, sub_self, zero_div]

end

end ReciprocalSeam.JointField.TwoFaces
