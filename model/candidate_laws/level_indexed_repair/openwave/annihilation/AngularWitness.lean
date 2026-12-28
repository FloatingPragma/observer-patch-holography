import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

/-! An angular energy detector stores its zeroth, first and second moments in
one projection. Its determinant separates three directions without assigning
a photon count to a deposit. Energies and directions need physical calibration. -/

namespace OPH.Annihilation

structure Moments where
  e : ℝ
  x : ℝ
  y : ℝ
  xx : ℝ
  xy : ℝ
  yy : ℝ

def ray (e x y : ℝ) : Moments := ⟨e, e*x, e*y, e*x*x, e*x*y, e*y*y⟩

def pool (a b : Moments) : Moments :=
  ⟨a.e+b.e, a.x+b.x, a.y+b.y, a.xx+b.xx, a.xy+b.xy, a.yy+b.yy⟩

def witness (m : Moments) : ℝ :=
  m.e * (m.xx * m.yy - m.xy^2) - m.x * (m.x * m.yy - m.y * m.xy)
    + m.y * (m.x * m.xy - m.y * m.xx)

theorem collinear_split (a b x y : ℝ) : pool (ray a x y) (ray b x y) = ray (a+b) x y := by
  unfold pool ray
  congr 1 <;> ring

theorem two_directions (a x y b u v : ℝ) :
    witness (pool (ray a x y) (ray b u v)) = 0 := by
  unfold witness pool ray
  ring

theorem three_directions (a x y b u v c s t : ℝ) :
    witness (pool (pool (ray a x y) (ray b u v)) (ray c s t)) =
      a*b*c * ((u-x)*(t-y) - (s-x)*(v-y))^2 := by
  unfold witness pool ray
  ring

/-- A closed independent upper budget bounds every possible residual product's energy. -/
theorem product_below_gap {ι : Type*} [Fintype ι] (energy : ι → ℝ)
    (positive : ∀ i, 0 ≤ energy i) {δ gap : ℝ}
    (budget : ∑ i, energy i ≤ δ) (resolution : δ < gap) (i : ι) : energy i < gap := by
  have hi : energy i ≤ ∑ j, energy j :=
    Finset.single_le_sum (fun j _ => positive j) (Finset.mem_univ i)
  exact (hi.trans budget).trans_lt resolution

/-- No positive-energy unrecorded product is compatible with an exactly empty budget. -/
theorem zero_budget {ι : Type*} [Fintype ι] (energy : ι → ℝ) (positive : ∀ i, 0 < energy i)
    (budget : ∑ i, energy i ≤ 0) : IsEmpty ι := by
  exact ⟨fun i => (lt_irrefl _
    (product_below_gap energy (fun j => (positive j).le) budget (positive i) i))⟩

end OPH.Annihilation
