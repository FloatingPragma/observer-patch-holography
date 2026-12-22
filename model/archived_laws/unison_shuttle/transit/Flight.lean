import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Direct optical thresholds on ordered station clocks.
Hits give lower bounds on elapsed optical time. Misses provide strict
upper bounds only under the stated physical interpretation. No signal
is asserted to have travelled a chain of misses. -/

namespace Shuttle.Flight

/-- Four directed legs. Each E is the change of the relevant leg's
threshold on the miss side, paired by directed edge rather than order. -/
theorem four {s a b c h x y z m A B C D E F G H : ℝ}
    (ha : A ≤ a - s) (hb : B ≤ b - a)
    (hc : C ≤ c - b) (hd : D ≤ h - c)
    (mx : x - s < C + G) (my : y - x < D + H)
    (mz : z - y < A + E) (mm : m - z < B + F) :
    m - h < E + F + G + H := by
  linarith

/-- Three legs with opposite orientations. Each change can include
both a time variation and a violation of reciprocity. -/
theorem three {s a b h x y m A B C E F G : ℝ}
    (ha : A ≤ a - s) (hb : B ≤ b - a) (hc : C ≤ h - b)
    (mx : x - s < C + G) (my : y - x < B + F) (mm : m - y < A + E) :
    m - h < E + F + G := by
  linarith

/-- If both tours start at the same close and use the same four
fixed directed thresholds, the miss endpoint must be strictly earlier. -/
theorem directed {i j k : ℕ → ℝ} (inc : StrictMono i)
    {s a b c h x y z m : ℕ} {ij ji ik ki : ℝ}
    (ha : ij ≤ j a - i s) (hb : ji ≤ i b - j a)
    (hc : ik ≤ k c - i b) (hd : ki ≤ i h - k c)
    (mx : k x - i s < ik) (my : i y - k x < ki)
    (mz : j z - i y < ij) (mm : i m - j z < ji) :
    m < h := by
  have ht : i m < i h := by linarith
  exact lt_of_not_ge (fun le => (not_le_of_gt ht) (inc.monotone le))

/-- A triangle works when each leg has the same threshold in reverse. -/
theorem reciprocal {i j k : ℕ → ℝ} (inc : StrictMono i)
    {s a b h x y m : ℕ} {ij jk ki : ℝ}
    (ha : ij ≤ j a - i s) (hb : jk ≤ k b - j a) (hc : ki ≤ i h - k b)
    (mx : k x - i s < ki) (my : j y - k x < jk) (mm : i m - j y < ij) :
    m < h := by
  have ht : i m < i h := by linarith
  exact lt_of_not_ge (fun le => (not_le_of_gt ht) (inc.monotone le))

/-- Concrete label pattern at home 0 on 818010 with no added allowance. -/
theorem at_zero (i j k : ℕ → ℝ) (inc : StrictMono i)
    (A B C D : ℝ)
    (ha : A ≤ j 60 - i 48) (hb : B ≤ i 73 - j 60)
    (hc : C ≤ k 80 - i 73) (hd : D ≤ i 86 - k 80)
    (mx : k 55 - i 48 < C) (my : i 62 - k 55 < D)
    (mz : j 74 - i 62 < A) (mm : i 86 - j 74 < B) : False :=
  lt_irrefl _ (directed inc ha hb hc hd mx my mz mm)

/-- Concrete label pattern on 818010 with a one-write allowance.
The origin is 1019, the second station 572 and the third home 0. -/
theorem with_allowance (i j k : ℕ → ℝ) (inc : StrictMono i)
    (A B C D : ℝ)
    (ha : A ≤ j 14 - i 2) (hb : B ≤ i 24 - j 14)
    (hc : C ≤ k 31 - i 24) (hd : D ≤ i 39 - k 31)
    (mx : k 8 - i 2 < C) (my : i 15 - k 8 < D)
    (mz : j 27 - i 15 < A) (mm : i 39 - j 27 < B) : False :=
  lt_irrefl _ (directed inc ha hb hc hd mx my mz mm)

/-- On 919006, the three comparisons imply a change larger than one
third of the last optical interval at home zero on at least one leg. -/
theorem third_at_zero (i j k : ℕ → ℝ)
    (A B C E F G : ℝ)
    (ha : A ≤ j 17 - i 6) (hb : B ≤ k 25 - j 17) (hc : C ≤ i 32 - k 25)
    (mx : k 13 - i 6 < C + G) (my : j 21 - k 13 < B + F)
    (mm : i 33 - j 21 < A + E) :
    (i 33 - i 32) / 3 < E ∨ (i 33 - i 32) / 3 < F ∨ (i 33 - i 32) / 3 < G := by
  have sum := three ha hb hc mx my mm
  by_cases he : (i 33 - i 32) / 3 < E
  · exact Or.inl he
  by_cases hf : (i 33 - i 32) / 3 < F
  · exact Or.inr (Or.inl hf)
  exact Or.inr (Or.inr (by linarith))

assert_no_sorry third_at_zero
#print axioms third_at_zero
assert_no_sorry four
assert_no_sorry three
assert_no_sorry directed
assert_no_sorry reciprocal
assert_no_sorry at_zero
assert_no_sorry with_allowance
#print axioms four
#print axioms three
#print axioms directed
#print axioms reciprocal
#print axioms at_zero
#print axioms with_allowance

end Shuttle.Flight
