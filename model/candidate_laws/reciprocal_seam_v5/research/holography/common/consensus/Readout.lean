import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Discharge the scalar parts of the inverse, leaving the separation and
history certificate as explicit finite inputs. -/

namespace V5Common.Readout

/-- First-arrival intensities for two calibrated contrasts determine the
oriented link, after inversion of sinc on the principal lobe. -/
theorem signed (x : ℝ) :
    ((2*x+4)^2 - (2*x+3)^2 - 7)/4 = x := by ring

/-- A path meeting two successive edges goes out and back in complementary
time slots. The detector sees a whole number of repeats. -/
theorem turn (r t d m : ℕ) (h : d ≤ m) :
    (r + t + d + m) + (m - d) = r + t + 2*m := by omega

variable {W H : Type*}

/-- With a separated response, two compatible assignments must coincide. -/
theorem unique (p : W → ℝ) (e : ℝ)
    (sep : ∀ a b, a ≠ b → 2*e < |p a - p b|)
    (r : ℝ) (a b : W) (ha : |p a - r| ≤ e) (hb : |p b - r| ≤ e) :
    a = b := by
  by_contra ne
  have bound := sep a b ne
  rw [abs_le] at ha hb
  have h : |p a - p b| ≤ 2*e := by
    rw [abs_le]
    constructor <;> linarith
  exact (not_lt_of_ge h) bound

/-- Different homes can use different response functions. Their conclusions
agree on the field, and a separating load record fixes the public history. -/
theorem common (field : H → W) {L : Type*} (load : H → L)
    (refine : ∀ a b, field a = field b → load a = load b → a = b)
    (p q : W → ℝ) (e f : ℝ)
    (sp : ∀ a b, a ≠ b → 2*e < |p a - p b|)
    (sq : ∀ a b, a ≠ b → 2*f < |q a - q b|)
    (r s : ℝ) (u v h : H)
    (pr : |p (field h) - r| ≤ e) (qs : |q (field h) - s| ≤ f)
    (pu : |p (field u) - r| ≤ e) (qv : |q (field v) - s| ≤ f)
    (lu : load u = load h) (lv : load v = load h) : u = h ∧ v = h :=
  ⟨refine u h (unique p e sp r _ _ pu pr) lu,
    refine v h (unique q f sq s _ _ qv qs) lv⟩

/-- A field-only reader cannot separate records with identical profile. -/
theorem obstruction (field : H → W) (u v : H) (ne : u ≠ v)
    (same : field u = field v) (d : W → H) :
    ¬(d (field u) = u ∧ d (field v) = v) := by
  rintro ⟨a, b⟩
  exact ne (a.symm.trans ((congrArg d same).trans b))

assert_no_sorry signed
assert_no_sorry turn
assert_no_sorry unique
assert_no_sorry common
assert_no_sorry obstruction

end V5Common.Readout
