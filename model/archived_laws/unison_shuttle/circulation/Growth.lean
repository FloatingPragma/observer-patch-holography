import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Util.AssertNoSorry

/-! Growth of the central signal on a fixed simple oriented path.
All quantities refer to ideal signals. The signed edge balance,
trace ranges and block transfer condition are explicit inputs. -/

namespace Shuttle.Circulation

open Finset

/-- An endpoint of arbitrary positive degree d, with a and b the two imaginary block traces. -/
theorem endpoint (a b d : ℝ) (degree : 0 < d) (triplet : |a| ≤ 3) (doublet : |b| ≤ 2) :
    |(2/d) * ((2*a-3*b)/5)| ≤ (2/d)*(12/5) := by
  have pos : 0 < 2/d := by positivity
  rw [abs_mul, abs_of_pos pos]
  apply mul_le_mul_of_nonneg_left _ pos.le
  rw [abs_le] at triplet doublet ⊢
  constructor <;> linarith

/-- Ordered edge signals and transfers already include their orientation.
At each corner q is the consistently signed loop signal times 2/degree. -/
theorem path (m : ℕ) (old new f q : ℕ → ℝ)
    (step : ∀ i < m, new i - old i = f i - (q (i+1) - q i)) :
    (∑ i ∈ range m, new i) - (∑ i ∈ range m, old i) =
      (∑ i ∈ range m, f i) - (q m - q 0) := by
  rw [← sum_sub_distrib, ← sum_range_sub q, ← sum_sub_distrib]
  exact sum_congr rfl fun i hi => step i (mem_range.mp hi)

/-- Only the two endpoint values enter the worst opposing kick. -/
theorem increment (S S' J a b L R : ℝ) (left : |a| ≤ L) (right : |b| ≤ R)
    (balance : S' - S = J - (b-a)) : J - (L+R) ≤ S' - S := by
  rw [abs_le] at left right
  linarith

/-- Any interval with a bound on total signed transfer. -/
theorem interval (S J : ℕ → ℝ) (a n : ℕ) (C G : ℝ)
    (step : ∀ i < n, J (a+i) - C ≤ S (a+i+1) - S (a+i))
    (supply : G ≤ ∑ i ∈ range n, J (a+i)) :
    S a + G - C*n ≤ S (a+n) := by
  have h := sum_le_sum (s := range n) fun i hi => step i (mem_range.mp hi)
  rw [sum_sub_distrib, sum_const, card_range, nsmul_eq_mul,
    show (∑ i ∈ range n, (S (a+i+1) - S (a+i))) = S (a+n) - S a by
      simpa only [Nat.add_assoc, Nat.add_zero] using sum_range_sub (fun j => S (a+j)) n] at h
  linarith

/-- Growth at completed block boundaries, including a nonzero start. -/
theorem blocks (S J : ℕ → ℝ) (n k : ℕ) (C g : ℝ)
    (step : ∀ j < k, ∀ i < n, J (j*n+i) - C ≤ S (j*n+i+1) - S (j*n+i))
    (supply : ∀ j < k, g*n ≤ ∑ i ∈ range n, J (j*n+i)) :
    S 0 + (g-C)*(k*n : ℕ) ≤ S (k*n) := by
  induction k with
  | zero => simp
  | succ k ih =>
    have before := ih (fun j hj => step j (Nat.lt_succ_of_lt hj))
      (fun j hj => supply j (Nat.lt_succ_of_lt hj))
    have last := interval S J (k*n) n C (g*n) (step k k.lt_succ_self)
      (supply k k.lt_succ_self)
    rw [Nat.succ_mul, Nat.cast_add]
    linarith

/-- The oriented path uses each edge at most once, justifying the
energy budget. K can also include central energy off the path. -/
theorem kinetic (m : ℕ) (x : ℕ → ℝ) (S K : ℝ) (length : 0 < (m : ℝ))
    (signal : S = ∑ i ∈ range m, x i) (energy : ∑ i ∈ range m, x i ^ 2 ≤ 12*K) :
    S^2 / (12*m) ≤ K := by
  have h := sum_mul_sq_le_sq_mul_sq (range m) (fun _ => (1 : ℝ)) x
  simp only [one_mul, one_pow, sum_const, card_range, nsmul_eq_mul, mul_one, ← signal] at h
  apply (div_le_iff₀ (by positivity : (0 : ℝ) < 12*m)).mpr
  linarith [mul_le_mul_of_nonneg_left energy length.le]

/-- Two degree-six ends on five edges, quiet start and mean transfer
at least two per write. Use only complete blocks. -/
theorem six (S K t : ℝ) (time : 0 ≤ t)
    (bound : (2-((2/6)*(12/5)+(2/6)*(12/5)))*t ≤ S)
    (energy : S^2 / (12*5) ≤ K) : 2*t/5 ≤ S ∧ t^2/375 ≤ K := by
  have h : 2*t/5 ≤ S := by linarith
  exact ⟨h, by linarith [pow_le_pow_left₀ (by positivity : 0 ≤ 2*t/5) h 2]⟩

/-- At a sufficiently late *actual* boundary, no initial budget B
plus supply P per write suffices. The threshold absorbs S₀ of either sign. -/
theorem exceeds (S₀ S δ t m K B P : ℝ) (length : 0 < m) (time : 1 ≤ t)
    (rate : 0 < δ) (reserve : 0 ≤ B) (late : -2*S₀ ≤ δ*t)
    (long : 48*m*(B+P) < δ^2*t)
    (growth : S₀ + δ*t ≤ S) (energy : S^2 / (12*m) ≤ K) :
    B + P*t < K := by
  have pos : 0 < t := by linarith
  have lo : δ*t/2 ≤ S := by linarith
  have sq := pow_le_pow_left₀ (by positivity : 0 ≤ δ*t/2) lo 2
  have h := mul_lt_mul_of_pos_right long pos
  have bound : B+P*t ≤ (B+P)*t := by
    linarith [mul_le_mul_of_nonneg_left time reserve]
  have hi := (div_le_iff₀ (by positivity : 0 < 12*m)).mp energy
  apply lt_of_le_of_lt bound
  apply (mul_lt_mul_iff_right₀ length).mp
  linarith

/-- Lower bound on total signed transfer from a per-write minimum. -/
theorem accumulated (J : ℕ → ℝ) (a n : ℕ) (c : ℝ)
    (step : ∀ i < n, c ≤ J (a+i)) : c*n ≤ ∑ i ∈ range n, J (a+i) := by
  have h := sum_le_sum (s := range n) fun i hi => step i (mem_range.mp hi)
  rw [sum_const, card_range, nsmul_eq_mul, mul_comm] at h
  exact h

/-- Epochs end at writes with loss. Bound total transfers, rather
than assuming there is only one transfer in every write. -/
theorem completion (epochs hops strict writes : ℕ)
    (losses : epochs ≤ strict) (pairs : strict ≤ 11)
    (optional : hops ≤ 10 * epochs) (length : writes ≤ 11 * epochs) :
    hops + strict ≤ 121 ∧ writes ≤ 121 := by omega

/-- One approach, n forward writes, then an actual short completion of
r writes with at most 121 transfers. Only one such completion is needed. -/
theorem consent (S J : ℕ → ℝ) (n r : ℕ) (init : S 0 = 0) (short : r ≤ 121)
    (step : ∀ i < 36+n+r, J i - 8/5 ≤ S (i+1) - S i)
    (approach : ∑ i ∈ range 36, J i = 1)
    (forward : ∀ i < n, 2 ≤ J (36+i))
    (tail : -121 ≤ ∑ i ∈ range r, J (36+n+i)) :
    (2/5)*((n : ℝ)-928) ≤ S (36+n+r) := by
  have start := interval S J 0 36 (8/5) 1
    (fun i hi => step (0+i) (by omega)) (by simpa using approach.ge)
  have run := interval S J 36 n (8/5) (2*n)
    (fun i hi => step (36+i) (by omega)) (accumulated J 36 _ 2 forward)
  have endStep := interval S J (36+n) r (8/5) (-121)
    (fun i hi => step (36+n+i) (by omega)) tail
  have hr : (r : ℝ) ≤ 121 := by exact_mod_cast short
  norm_num only [Nat.zero_add, init, Nat.cast_ofNat] at start
  linarith

/-- Truncate before squaring. A negative lower limit gives no positive floor. -/
theorem terminal (n : ℕ) (S K : ℝ) (bound : (2/5)*((n : ℝ)-928) ≤ S)
    (energy : S^2 / (12*5) ≤ K) : (max 0 ((n : ℝ)-928))^2/375 ≤ K := by
  rcases le_total 0 ((n : ℝ)-928) with pos | neg
  · rw [max_eq_right pos]
    have h : 0 ≤ (2/5)*((n : ℝ)-928) := by positivity
    linarith [pow_le_pow_left₀ h bound 2]
  · rw [max_eq_left neg]
    linarith [sq_nonneg S]

/-- Supply is charged once per active write, including the approach
and the actual tail. The same reservoir and rate must cover all n. -/
theorem terminalExceeds (n r : ℕ) (S K B P : ℝ)
    (reserve : 0 ≤ B) (supply : 0 ≤ P) (short : r ≤ 121)
    (late : 1856 ≤ (n : ℝ)) (long : 1500*(B+158*P) < n)
    (bound : (2/5)*((n : ℝ)-928) ≤ S) (energy : S^2 / (12*5) ≤ K) :
    B + P*(36+n+r : ℕ) < K := by
  have h := exceeds (-1856/5) S (2/5) n 5 K (B+157*P) P
    (by norm_num) (by linarith) (by norm_num) (by positivity)
    (by linarith) (by linarith) (by linarith) energy
  have hr : (r : ℝ) ≤ 121 := by exact_mod_cast short
  apply lt_of_le_of_lt _ h
  norm_num only [Nat.cast_add, Nat.cast_ofNat]
  linarith [mul_le_mul_of_nonneg_left hr supply]

assert_no_sorry completion
assert_no_sorry accumulated
assert_no_sorry consent
assert_no_sorry terminal
assert_no_sorry terminalExceeds
#print axioms consent
#print axioms terminal
#print axioms terminalExceeds
assert_no_sorry endpoint
assert_no_sorry path
assert_no_sorry increment
assert_no_sorry interval
assert_no_sorry blocks
assert_no_sorry kinetic
assert_no_sorry six
assert_no_sorry exceeds
#print axioms path
#print axioms blocks
#print axioms kinetic
#print axioms exceeds

end Shuttle.Circulation
