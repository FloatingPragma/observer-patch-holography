import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-!
Two independent opposite-winding mixtures, and the consequences of the
measured four-word response. Kernel, contact expansion and calibration
are inputs here. No statement about a continuum limit is assumed proved by Lean.
-/
namespace ReciprocalSeam.ClockPair
noncomputable section
set_option autoImplicit false

def first (x y z : ℝ) : ℝ := x + y/2 - z/2
def second (x y z : ℝ) : ℝ := x - (y+z)/2

def work (F h cosHalf : ℝ) := 35/2 + h*F/2 - h*cosHalf/4
def acceleration (h b near far : ℝ) := -(h/2)*b*(near-far)/16

theorem mixtures (F cosHalf near far : ℝ) :
    let h := first 0 1 0
    let k := first (2/3) 0 (1/3)
    let u := second 0 1 0
    let v := second (2/3) 0 (1/3)
    h = 1/2 ∧ h = k ∧ u = -(1/2) ∧ u = -v ∧
    work F h cosHalf = work F k cosHalf ∧
    (work F h (-1) - work F h 1)/8 = 1/32 ∧
    acceleration h u near far = (near-far)/128 ∧
    acceleration k v near far = -acceleration h u near far := by
  dsimp [first, second, work, acceleration]
  refine ⟨?_,?_,?_,?_,?_,?_,?_,?_⟩ <;> ring

theorem resolve (a b common signed : ℝ)
    (ha : a = common + signed) (hb : b = common - signed) :
    common = (a+b)/2 ∧ signed = (a-b)/2 := by
  constructor <;> linarith

theorem null_bound (a b common signed da db e : ℝ)
    (ha : a = common + signed + da) (hb : b = common - signed + db)
    (la : -e ≤ da) (ua : da ≤ e) (lb : -e ≤ db) (ub : db ≤ e) :
    (a+b)/2 - e ≤ common ∧ common ≤ (a+b)/2 + e := by
  constructor <;> linarith

/-- The finite central difference of the four aligned pair terms.
The common argument 1/R cancels, with no differentiation of a remainder. -/
theorem aligned (C r : ℝ) (hr : 1 < r) :
    let near := -C/2 * (1/r + 1/(r-1))
    let far := -C/2 * (1/(r+1) + 1/r)
    acceleration (1/2) (-(1/2)) near far = -C / (128*(r^2-1)) := by
  have hm : r - 1 ≠ 0 := by linarith
  have hp : r + 1 ≠ 0 := by linarith
  have h : r^2 - 1 ≠ 0 := by nlinarith
  have hr0 : r ≠ 0 := by linarith
  dsimp [acceleration]
  field_simp
  ring

theorem tolerances (a b n f e : ℝ)
    (hn : -e ≤ a-n ∧ a-n ≤ e) (hf : -e ≤ b-f ∧ b-f ≤ e) :
    let d := acceleration (1/2) (-(1/2)) a b - acceleration (1/2) (-(1/2)) n f
    (-e/64) ≤ d ∧ d ≤ e/64 := by
  dsimp [acceleration]
  constructor <;> linarith

assert_no_sorry mixtures
assert_no_sorry resolve
assert_no_sorry null_bound
assert_no_sorry aligned
assert_no_sorry tolerances
end
end ReciprocalSeam.ClockPair
