import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.ObserverClock

/-- Adjacent hops with distinct slots
    take complementary waits on the two legs. -/
theorem complementary (period a b : ℕ) (ha : a < period) (hb : b < period)
    (hne : a ≠ b) :
    (if a < b then b-a else period+b-a) +
    (if b < a then a-b else period+a-b) = period := by
  split <;> split <;> omega

theorem echoTime (period : ℕ) (pairs : List (ℕ × ℕ))
    (h : ∀ x ∈ pairs, x.1 + x.2 = period) :
    (pairs.map Prod.fst).sum + period + (pairs.map Prod.snd).sum =
    (pairs.length + 1) * period := by
  induction pairs with
  | nil => simp
  | cons x xs ih =>
    have a := h x (by simp)
    have b := ih (fun y hy => h y (by simp [hy]))
    simp only [List.map_cons, List.sum_cons, List.length_cons, Nat.add_mul, one_mul] at *
    omega

/-- For the extreme two changes, the common reply shift cancels.
    Independent errors of size e in the two changes give at most e error. -/
theorem rangeDelay (d k hi lo e : ℝ) (a : |hi-(k+d)| ≤ e)
    (b : |lo-(k-d)| ≤ e) :
    |(hi-lo)/2-d| ≤ e ∧ |(hi+lo)/2-k| ≤ e := by
  rw [abs_le] at a b
  constructor <;> rw [abs_le] <;> constructor <;> linarith

/-- The transfer lower bound uses the separate trigonometric premise
    sin²(w) ≥ 1/2 for pi/4 ≤ w < pi/2. -/
theorem transfer (g2 d2 s p : ℝ) (hg : 9/16 ≤ g2)
    (hd : d2 ≤ 1/576) (hs : 1/2 ≤ s) (hp : 0 ≤ p)
    (rule : p * (g2+d2) = g2*s) : 162/325 ≤ p := by
  by_contra! h
  have a := mul_nonneg hp (show 0 ≤ 1/576-d2 by linarith)
  have b := mul_nonneg (show 0 ≤ g2 by linarith) (show 0 ≤ s-1/2 by linarith)
  have c := mul_nonneg (show 0 ≤ 162/325-p by linarith) (show 0 ≤ g2-9/16 by linarith)
  nlinarith

/-- The class-changing contact and the two successive transfers have
    the indicated conditional probabilities. -/
theorem early (p q r : ℝ) (hp : 162/325 ≤ p) (up : p ≤ 1)
    (hq : 162/325 ≤ q) (hr : 162/325 ≤ r) :
    (1-p)*(1-q*r) < 377/1000 := by
  have a : (162/325 : ℝ)^2 ≤ q*r := by
    nlinarith [mul_nonneg (show 0 ≤ q-162/325 by linarith) (show 0 ≤ r-162/325 by linarith)]
  nlinarith [mul_nonneg (show 0 ≤ 1-p by linarith)
    (show 0 ≤ q*r-(162/325)^2 by linarith)]

theorem mixture (a b t : ℝ) (ha : a < 377/1000) (hb : b < 377/1000)
    (lo : 0 ≤ t) (hi : t ≤ 1) :
    t*a+(1-t)*b < 377/1000 := by
  rcases le_total a b with h|h
  · nlinarith
  · nlinarith [mul_nonneg (show 0 ≤ 1-t by linarith) (show 0 ≤ a-b by linarith)]

end ReciprocalSeam.ObserverClock

namespace ReciprocalSeam.ObserverClock

/-- Variation of a single electric coordinate in two adjacent intervals.
    k is the local diagonal and f the contraction of the other coordinates
    with this row of a symmetric response matrix. -/
noncomputable def twoTerms (u v w k f : ℝ) : ℝ :=
  ((v-u)^2 + (w-v)^2 - k*v^2)/2 - f*v

theorem vary (u v w k f e : ℝ) :
    twoTerms u (v+e) w k f - twoTerms u v w k f =
      e * (2*v-u-w-k*v-f) + (1-k/2)*e^2 := by
  unfold twoTerms
  ring

/-- A matched source and area comparison can constrain only this same
    combination if the stress is shifted by a multiple of the metric. -/
theorem sameResidual (g curvature stress coupling volume shift : ℝ) :
    curvature + (volume+coupling*shift)*g - coupling*(stress+shift*g) =
      curvature + volume*g - coupling*stress := by ring

end ReciprocalSeam.ObserverClock
