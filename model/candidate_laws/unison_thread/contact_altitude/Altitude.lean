import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Conditional timing consequences of three ordered contacts.
The geometric projection bounds, monotonicity and concavity of the
delay function, and interpretation of reports as point events are inputs. -/
namespace Thread.ContactAltitude

/-- A projected middle contact has weights a, b whose sum after radial
normalization is at least one. Each endpoint lies on its own plane. -/
theorem openPath {a b h h₁ h₃ x y : ℝ}
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hw : 1 ≤ a + b)
    (hh : 0 ≤ h) (he : h ≤ h₁) (hf : h ≤ h₃)
    (hx : a * h₁ ≤ x) (hy : b * h₃ ≤ y) : h ≤ x + y := by
  have p := mul_le_mul_of_nonneg_left he ha
  have q := mul_le_mul_of_nonneg_left hf hb
  have r := mul_le_mul_of_nonneg_right hw hh
  linarith

/-- Nonnegative, increasing, concave cost vanishing at zero.
Only the two interpolation chords through h/2 are needed below. -/
def Shape (L : ℝ → ℝ) : Prop :=
  L 0 = 0 ∧ Monotone L ∧
  ∀ a b t : ℝ, 0 ≤ a → 0 ≤ b → 0 ≤ t → t ≤ 1 →
  (1-t)*L a + t*L b ≤ L ((1-t)*a + t*b)

/-- x is a shortest chord among the three. Any bound w below the two
endpoint costs is necessary, including their minimum. -/
theorem cycle {L : ℝ → ℝ} (shape : Shape L)
    {h x y z w : ℝ} (hp : 0 < h) (hx : 0 ≤ x) (xy : x ≤ y) (xz : x ≤ z)
    (a : h ≤ x+y) (b : h ≤ x+z)
    (first : w ≤ 2*L h) (second : w ≤ 3*L (h/2)) :
    w ≤ L x + L y + L z := by
  obtain ⟨zero,up,conc⟩ := shape
  by_cases large : h/2 ≤ x
  · have p := up large
    have q := up xy
    have r := up xz
    linarith
  let t := 2*x/h
  have ht : 0 ≤ t := div_nonneg (by linarith) hp.le
  have hu : t ≤ 1 := (div_le_iff₀ hp).mpr (by linarith)
  have eq : t*h = 2*x := div_mul_cancel₀ _ hp.ne'
  have mid : 0 ≤ h/2 := by linarith
  have p := conc 0 (h/2) t le_rfl mid ht hu
  rw [zero] at p
  have q := conc h (h/2) t hp.le mid ht hu
  have r := p.trans (up (show (1-t)*0+t*(h/2) ≤ x by linarith))
  have s := q.trans (up (show (1-t)*h+t*(h/2) ≤ y by linarith))
  have v := q.trans (up (show (1-t)*h+t*(h/2) ≤ z by linarith))
  have i := mul_le_mul_of_nonneg_left first (sub_nonneg.mpr hu)
  have j := mul_le_mul_of_nonneg_left second ht
  linarith

/-- If each contact can miss its edge by a chord of ε, four
endpoint errors enter a lower bound on the two consecutive chords. -/
theorem aperture {h x y a b ε : ℝ} (gap : h ≤ a+b)
    (left : a ≤ x+2*ε) (right : b ≤ y+2*ε) : h-4*ε ≤ x+y := by
  linarith

/-- The interval budget on the worldtube fails even the open path. -/
theorem surface {h x y q : ℝ} (hh : 0.1334388 ≤ h)
    (gap : h ≤ x+y) (fit : x+y ≤ q) (clock : q ≤ 0.06147153) : False := by
  linarith

/-- Iterate a lower bound on each ratio of Milne times. -/
theorem repeated (s : ℕ → ℝ) {r : ℝ} (hr : 0 ≤ r) (n : ℕ)
    (step : ∀ i < n, r*s i ≤ s (i+1)) : r^n * s 0 ≤ s n := by
  induction n with
  | zero => simp
  | succ n ih =>
    have prev := ih (fun i hi => step i (Nat.lt_succ_of_lt hi))
    rw [pow_succ',mul_assoc]
    exact (mul_le_mul_of_nonneg_left prev hr).trans (step n (Nat.lt_succ_self _))

assert_no_sorry openPath
assert_no_sorry cycle
assert_no_sorry aperture
assert_no_sorry surface
assert_no_sorry repeated
#print axioms cycle
#print axioms repeated

end Thread.ContactAltitude
