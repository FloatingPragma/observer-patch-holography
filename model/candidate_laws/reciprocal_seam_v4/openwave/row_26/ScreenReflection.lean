import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A calibrated pair of axial marks and the effect of exchanging the
marks at just one station. Squared Euclidean ranges in one common chart
and the correspondence between stations are inputs. -/

namespace ReciprocalSeam.ScreenReflection
noncomputable section

structure Point where
  x : ℝ
  y : ℝ
  z : ℝ

def D (p q : Point) : ℝ := (p.x-q.x)^2 + (p.y-q.y)^2 + (p.z-q.z)^2

def mirror (q : Point) : Point := ⟨q.x, q.y, -q.z⟩

def pair (x low high : ℝ) : Point := ⟨x, (low+high)/2, (high-low)/2⟩

theorem exchange (x low high : ℝ) :
    pair x high low = mirror (pair x low high) := by
  unfold pair mirror
  dsimp
  congr 1 <;> ring

theorem contrast (p q : Point) :
    D p (mirror q) - D p q = 4*p.z*q.z := by
  dsimp [D, mirror]
  ring

theorem anchor (q m : Point) (hm : m = mirror q) :
    Real.sqrt (D q m) = 2*|q.z| := by
  have h : D q m = (2*q.z)^2 := by
    rw [hm]
    dsimp [D, mirror]
    ring
  rw [h, Real.sqrt_sq_eq_abs, abs_mul, abs_of_pos (show (0:ℝ) < 2 by linarith)]

theorem bisector (p q m : Point) (hm : m = mirror q) (hq : q.z ≠ 0) :
    D p m = D p q ↔ p.z = 0 := by
  rw [hm, ← sub_eq_zero, contrast]
  simp [hq]

theorem depth (p q m : Point) (hm : m = mirror q) (hq : q.z ≠ 0) :
    (D p m - D p q) / (4*q.z) = p.z := by
  rw [hm, contrast, div_eq_iff (mul_ne_zero (by linarith) hq)]
  ring

/-- Orient the normal toward q. Then the three squared ranges alone give
the signed distance of any p from the perpendicular bisector. -/
theorem signed_distance (p q m : Point) (hm : m = mirror q) (hq : 0 < q.z) :
    (D p m - D p q) / (2*Real.sqrt (D q m)) = p.z := by
  rw [anchor q m hm, abs_of_pos hq, show 2*(2*q.z) = 4*q.z by ring]
  exact depth p q m hm hq.ne'

def shift (p : Point) (t : ℝ) : Point := ⟨p.x, p.y, p.z+t⟩

theorem opposite (x low high t : ℝ) :
    pair x (low-t) (high+t) = shift (pair x low high) t := by
  dsimp [pair, shift]
  congr 1 <;> ring

/-- The two input ranges stay individually fixed on every unflipped pair.
Any product formed only from these two inputs therefore stays fixed too. -/
theorem unflipped_inputs (x y a b c d t : ℝ) :
    (x-y)^2 + ((a-t)-(c-t))^2 = (x-y)^2 + (a-c)^2 ∧
    (x-y)^2 + ((b+t)-(d+t))^2 = (x-y)^2 + (b-d)^2 := by
  constructor <;> ring

theorem unflipped (p q : Point) (t : ℝ) :
    D (shift p t) (shift q t) = D p q := by
  dsimp [D, shift]
  ring

theorem flipped_change (p q : Point) (t : ℝ) :
    D (shift p t) (mirror (shift q t)) - D p (mirror q) =
      4*t*(p.z+q.z+t) := by
  dsimp [D, shift, mirror]
  ring

theorem separates (p q : Point) (hp : 0 ≤ p.z) (hq : 0 ≤ q.z)
    {t : ℝ} (ht : 0 < t) :
    D p (mirror q) < D (shift p t) (mirror (shift q t)) := by
  rw [← sub_pos, flipped_change]
  exact mul_pos (mul_pos (by linarith) ht) (by linarith)

assert_no_sorry exchange
assert_no_sorry contrast
assert_no_sorry anchor
assert_no_sorry bisector
assert_no_sorry depth
assert_no_sorry signed_distance
assert_no_sorry opposite
assert_no_sorry unflipped_inputs
assert_no_sorry unflipped
assert_no_sorry flipped_change
assert_no_sorry separates

end
end ReciprocalSeam.ScreenReflection
