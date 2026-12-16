import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! A single instrument applied to either mixture. Its two component laws
include every outcome, even when future questions depend on earlier answers.
The old-word weight match is a separate premise. -/

namespace ReciprocalSeam.WordSupport
open Real
noncomputable section

def low (u v : ℝ) := (u + 4095*v)/4096
def high (u v : ℝ) := (u + v)/2

theorem domination {u v : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) :
    2048 * low u v ≤ 4095 * high u v ∧ high u v ≤ 2048 * low u v := by
  unfold low high
  constructor <;> linarith

theorem admitted {u v : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) :
    0 < low u v ↔ 0 < high u v := by
  obtain ⟨h, g⟩ := domination hu hv
  constructor <;> intro hp <;> linarith

variable {W Y : Type*} [Fintype Y]

def completions (p : W → Y → ℝ) (w : W) : Finset Y := by
  classical
  exact Finset.univ.filter fun y => 0 < p w y

def countScore [Fintype W] (p : W → Y → ℝ) (weight : W → ℝ) : ℝ :=
  ∑ w, weight w * log ((completions p w).card : ℝ)

variable (u v : W → Y → ℝ) (hu : ∀ w y, 0 ≤ u w y) (hv : ∀ w y, 0 ≤ v w y)
include hu hv

theorem identical (w : W) :
    completions (fun i j => low (u i j) (v i j)) w =
    completions (fun i j => high (u i j) (v i j)) w := by
  classical
  ext y
  simp only [completions, Finset.mem_filter, Finset.mem_univ, true_and]
  exact admitted (hu w y) (hv w y)

theorem fixed [Fintype W] (a b : W → ℝ) (agree : ∀ w, a w = b w) :
    countScore (fun i j => low (u i j) (v i j)) a =
    countScore (fun i j => high (u i j) (v i j)) b := by
  unfold countScore
  refine Finset.sum_congr rfl ?_
  intro w _
  rw [identical u v hu hv w, agree w]

theorem deficit [Fintype W] (a b : W → ℝ) (agree : ∀ w, a w = b w)
    (s₀ s₁ cap d₀ d₁ : ℝ)
    (reference : cap - (s₀ + countScore (fun i j => low (u i j) (v i j)) a) ≤ d₀)
    (ceiling : s₁ + countScore (fun i j => high (u i j) (v i j)) b ≤ cap + d₁) :
    s₁ - s₀ ≤ d₀ + d₁ := by
  rw [fixed u v hu hv a b agree] at reference
  linarith

assert_no_sorry domination
assert_no_sorry admitted
assert_no_sorry identical
assert_no_sorry fixed
assert_no_sorry deficit

end
end ReciprocalSeam.WordSupport
