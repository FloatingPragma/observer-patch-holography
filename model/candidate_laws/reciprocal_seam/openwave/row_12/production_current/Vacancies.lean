import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Logic.Relation

namespace ReciprocalSeam.Vacancies

-- The readings have been put over a single common denominator.
variable {V : Type*} [DecidableEq V] {edge : V → V → Prop}

/-- One fixed pair of opposite seam offsets contributes this divergence. -/
def pulse (i j : V) (k : ℤ) (v : V) : ℤ :=
  (if v = i then k else 0) - (if v = j then k else 0)

/-- Finite sums of those contributions. Repeated contributions on a seam
can be collected into one number at each end with opposite signs. -/
inductive Calibrates (edge : V → V → Prop) : (V → ℤ) → Prop
  | zero : Calibrates edge (fun _ => 0)
  | seam {i j : V} (h : edge i j) (k : ℤ) : Calibrates edge (pulse i j k)
  | add {a b : V → ℤ} : Calibrates edge a → Calibrates edge b →
      Calibrates edge (fun v => a v + b v)

theorem route {i j : V} (path : Relation.ReflTransGen edge i j) (k : ℤ) :
    Calibrates edge (pulse i j k) := by
  induction path with
  | refl =>
      have eq : pulse i i k = (fun _ => 0) := by funext v; simp [pulse]
      rw [eq]
      exact .zero
  | @tail a b _ step ih =>
      have eq : pulse i b k = (fun v => pulse i a k v + pulse a b k v) := by
        funext v
        unfold pulse
        omega
      rw [eq]
      exact .add ih (.seam step k)

theorem viaRoot (b : V → ℤ) (r : V) (paths : ∀ i, Relation.ReflTransGen edge i r)
    (s : Finset V) :
    Calibrates edge (fun v =>
      (if v ∈ s then b v else 0) - (if v = r then ∑ i ∈ s, b i else 0)) := by
  induction s using Finset.induction_on with
  | empty => simpa using (Calibrates.zero (edge := edge))
  | @insert a s ha ih =>
      let f (v : V) := (if v ∈ s then b v else 0) - (if v = r then ∑ i ∈ s, b i else 0)
      have eq : (fun v => (if v ∈ insert a s then b v else 0) -
          (if v = r then ∑ i ∈ insert a s, b i else 0)) =
          (fun v => pulse a r (b a) v + f v) := by
        funext v
        simp only [Finset.sum_insert ha, Finset.mem_insert, pulse, f]
        by_cases h : v = a
        · subst v
          simp only [ha, true_or, ↓reduceIte]
          split <;> omega
        · simp only [h, false_or, ↓reduceIte]
          by_cases g : v = r
          · simp only [g, ↓reduceIte]
            omega
          · simp only [g, ↓reduceIte]
            omega
      rw [eq]
      exact .add (route (paths a) (b a)) ih

/-- Apply separately to each complete connected component. Each b i is
the sum at i on its vacancy record. The records may be from different events. -/
theorem sharedZero [Fintype V] (b : V → ℤ) (r : V)
    (paths : ∀ i, Relation.ReflTransGen edge i r) :
    Calibrates edge b ↔ ∑ i, b i = 0 := by
  constructor
  · intro h
    induction h with
    | zero => simp
    | seam _ _ => simp [pulse, Finset.sum_sub_distrib]
    | add _ _ ih jh => simp [Finset.sum_add_distrib, ih, jh]
  · intro h
    simpa [h] using viaRoot b r paths Finset.univ

/-- A later vacancy fixes the same subtraction as an earlier one, provided
the local difference of signed sum and material reading was preserved. -/
theorem vacancyTransport (empty sensed q : ℤ) (invariant : sensed - q = empty - 0) :
    sensed - empty = q := by omega

theorem sixTips {a b c weak : ℤ}
    (balance : 2 * weak - 2 * (a + b + c) = 0)
    (sameAB : a = b) (sameBC : b = c) : 3 * a = weak := by omega

/-- At every selected centre take the two contrasts involving it. -/
theorem predict (a b c probe : ℤ) (total : a + b + c + probe = 0) :
    3*a = -probe + (a-b) + (a-c) := by omega

theorem reverseShift {a old weak : ℤ} (h : 3*a = 3*old + weak) :
    3*(a-old) = weak := by omega

end ReciprocalSeam.Vacancies
