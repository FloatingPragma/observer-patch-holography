import Std

/-! Conditional power of a test of independent binary reports. Each
    sign has a stopped plus probability q and two likelihood ratios.
    The geometry that realizes q is checked separately. -/
namespace Spindle.Stopped

structure Sign where
  q : Rat
  r : Rat
  s : Rat
  pos : 0 < q
  below : q < 1
  plus : 0 ≤ r
  minus : 0 ≤ s
  normalized : q*r + (1-q)*s = 1

def read (active : Bool) : List Sign → (List Bool → Rat) → Rat
  | [], f => f []
  | x :: xs, f =>
    let p := if active then x.q*x.r else x.q
    p * read active xs (fun v => f (true :: v)) +
      (1-p) * read active xs (fun v => f (false :: v))

def moment : List Sign → Rat
  | [] => 1
  | x :: xs => (x.q*x.r*x.r + (1-x.q)*x.s*x.s) * moment xs

/-- Each factor is one plus the squared probability gap divided by the null variance. -/
theorem factor (x : Sign) :
    (x.q*x.r*x.r + (1-x.q)*x.s*x.s - 1) * (x.q*(1-x.q)) =
      (x.q*x.r-x.q)*(x.q*x.r-x.q) := by
  have h := x.normalized
  grind

/-- A weighted square bound for any randomized decision on the whole word. -/
theorem weighted (xs : List Sign) (f : List Bool → Rat) (hf : ∀ v, 0 ≤ f v ∧ f v ≤ 1)
    (a b : Rat) :
    2*a*b*read true xs f ≤ a*a*read false xs f + b*b*moment xs := by
  induction xs generalizing f a b with
  | nil =>
    simp only [read, moment]
    have h := hf []
    have sq (x : Rat) : 0 ≤ x*x := by
      by_cases k : 0 ≤ x
      · exact Rat.mul_nonneg k k
      · have := Rat.mul_nonneg (show 0 ≤ -x by grind) (show 0 ≤ -x by grind)
        grind
    have := Rat.mul_nonneg (sq (a-b)) h.1
    have := Rat.mul_le_mul_of_nonneg_left h.2 (sq b)
    grind
  | cons x xs ih =>
    simp only [read, if_true, Bool.false_eq_true, if_false]
    have u := Rat.mul_le_mul_of_nonneg_left
      (ih (fun v => f (true :: v)) (fun v => hf _) a (b*x.r)) (Rat.le_of_lt x.pos)
    have v := Rat.mul_le_mul_of_nonneg_left
      (ih (fun v => f (false :: v)) (fun v => hf _) a (b*x.s)) (show 0 ≤ 1-x.q by
        have := x.below
        grind)
    rw [show 1-x.q*x.r = (1-x.q)*x.s by have := x.normalized; grind, moment]
    grind

/-- Squared power is bounded by size times the product of second moments. -/
theorem ceiling (xs : List Sign) (f : List Bool → Rat) (hf : ∀ v, 0 ≤ f v ∧ f v ≤ 1)
    (alpha : Rat) (ha : 0 < alpha) (size : read false xs f ≤ alpha) :
    read true xs f * read true xs f ≤ alpha * moment xs := by
  have h := weighted xs f hf (read true xs f) alpha
  have pos : 0 ≤ read true xs f * read true xs f := by
    by_cases k : 0 ≤ read true xs f
    · exact Rat.mul_nonneg k k
    · have u : 0 ≤ -read true xs f := by grind
      have := Rat.mul_nonneg u u
      grind
  have := Rat.mul_le_mul_of_nonneg_left size pos
  apply Rat.le_of_mul_le_mul_left _ ha
  grind

end Spindle.Stopped
