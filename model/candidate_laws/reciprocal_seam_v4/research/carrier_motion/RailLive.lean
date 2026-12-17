import Mathlib.Algebra.Module.LinearMap.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Local count, exchange and exterior echo implications. -/
namespace ReciprocalSeamV4.RailLive

abbrev Pair := ℤ × ℤ

def mix (x y : Pair) : Pair := (x.1 - y.2, x.2 + y.1)

def weight (x : Pair) : ℤ := x.1 ^ 2 + x.2 ^ 2

/-- Multiply all amplitudes at count n by (1+i)^n. The first entry is the
    next partner, the second is home and the third is the idle leaf. -/
def clock : ℕ → Pair × Pair × Pair
  | 0 => ((1,0),(0,0),(0,0))
  | n+1 =>
    let (u,v,w) := clock n
    (mix w w, mix v u, mix u v)

def numerator (n : ℕ) : ℤ := weight (clock n).2.1

theorem normalize (n : ℕ) :
    weight (clock n).1 + weight (clock n).2.1 + weight (clock n).2.2 = 2 ^ n := by
  induction n with
  | zero => decide
  | succ n ih =>
    rw [clock, pow_succ, ← ih]
    simp only [weight, mix]
    ring

theorem parity (n : ℕ) :
    ((clock (n+1)).1.1 + (clock (n+1)).1.2) % 2 = 0 ∧
    ((clock (n+1)).2.1.1 + (clock (n+1)).2.1.2) % 2 = 1 := by
  induction n with
  | zero => decide
  | succ n ih =>
    rw [clock]
    simp only [mix]
    rcases ih with ⟨hu,hv⟩
    constructor
    · omega
    · generalize (clock (n+1)).1.1 = a, (clock (n+1)).1.2 = b,
        (clock (n+1)).2.1.1 = c, (clock (n+1)).2.1.2 = d at *
      have eq : c - b + (d + a) = (c + d) + (a + b) - b * 2 := by ring
      rw [eq, Int.sub_mul_emod_self_right, Int.add_emod, hv, hu]
      decide

theorem oddWeight (n : ℕ) : ∃ z : ℤ, numerator (n+1) = 2*z + 1 := by
  let x := (clock (n+1)).2.1.1
  let y := (clock (n+1)).2.1.2
  have h : (x+y)%2 = 1 := (parity n).2
  obtain ⟨a,ha⟩ : ∃ a : ℤ, x+y=2*a+1 := ⟨(x+y)/2, by omega⟩
  change ∃ z : ℤ, x^2 + y^2 = 2*z + 1
  refine ⟨2*a^2+2*a-x*y, ?_⟩
  have eq := congrArg (fun t : ℤ => t^2) ha
  dsimp at eq
  linarith

/-- Clearing the smaller denominator reduces a putative coincidence to this equation. -/
theorem differentCounts (n k : ℕ) :
    numerator (n+k+1) ≠ numerator n * 2^(k+1) := by
  obtain ⟨z, hz⟩ := oddWeight (n+k)
  rw [hz, pow_succ, ← mul_assoc]
  omega

/-- Decoding the wanted rows can tolerate an arbitrary continuing input
    if the measured inverse kills every such column. -/
theorem recover {V W Z : Type} [AddCommGroup V] [Module ℝ V] [AddCommGroup W]
    [Module ℝ W] [AddCommGroup Z] [Module ℝ Z] (signal : V →ₗ[ℝ] Z)
    (later : W →ₗ[ℝ] Z) (read : Z →ₗ[ℝ] V)
    (hs : ∀ v, read (signal v) = v) (hl : ∀ w, read (later w) = 0)
    (v : V) (w : W) : read (signal v + later w) = v := by
  rw [map_add, hs, hl, add_zero]

/-- Free illumination cancels between opposite launches.
    Here k is the signed return coefficient, including contact orientation. -/
theorem firstEcho (a d k p q b : ℝ) :
    ((a+d-k*p/54)+(a-d-k*q/54))/2 - (a-k*b/54) =
      k*(b-(p+q)/2)/54 := by ring

/-- The factors are 1-cos X and 1-cos Y. Avoid multiplying signed lower bounds. -/
theorem lossBound (u v x y : ℝ)
    (hu : u ≤ x/2) (hv : v ≤ y/2) (lo : y/2-y^2/24 ≤ v)
    (pu : 0 ≤ u) (pv : 0 ≤ v) :
    y/2-y^2/24-x*y/4 ≤ (1-u)*v ∧ (1-u)*v ≤ y/2 := by
  have h := mul_le_mul hu hv pv (le_trans pu hu)
  constructor
  · linarith
  · linarith [mul_nonneg pu pv]

/-- Error in each of the three raw means adds at most twice the tolerance. -/
theorem evenNoise (a b c e : ℝ)
    (ha : -e ≤ a ∧ a ≤ e) (hb : -e ≤ b ∧ b ≤ e) (hc : -e ≤ c ∧ c ≤ e) :
    -2*e ≤ (a+b)/2-c ∧ (a+b)/2-c ≤ 2*e := by
  constructor <;> linarith

theorem readable (v z f : ℝ) (error : -f/2 < z-v ∧ z-v < f/2) :
    (v = 0 → -f/2 < z ∧ z < f/2) ∧ (f ≤ v → f/2 < z) ∧ (v ≤ -f → z < -f/2) := by
  refine ⟨?_, ?_, ?_⟩
  · intro h; constructor <;> linarith
  · intro h; linarith
  · intro h; linarith

/-- The two deficits are nonnegative. The error pays the larger deficit only. -/
theorem echoPredicts (p l a u v r e : ℝ)
    (hp : a-u ≤ p ∧ p ≤ a) (hl : a-u ≤ l ∧ l ≤ a)
    (hn : -e ≤ v-l ∧ v-l ≤ e) (bound : u+e ≤ r) :
    -r ≤ v-p ∧ v-p ≤ r := by
  constructor <;> linarith

assert_no_sorry echoPredicts
assert_no_sorry normalize
assert_no_sorry parity
assert_no_sorry oddWeight
assert_no_sorry differentCounts
assert_no_sorry recover
assert_no_sorry firstEcho
assert_no_sorry lossBound
assert_no_sorry evenNoise
assert_no_sorry readable

end ReciprocalSeamV4.RailLive
