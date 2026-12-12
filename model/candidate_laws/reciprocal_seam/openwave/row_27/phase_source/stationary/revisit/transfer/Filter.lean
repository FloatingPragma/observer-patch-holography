import Mathlib.RingTheory.PowerSeries.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Causal filters on a common comparison index. Coefficient n is the reading
at comparison n. Multiplication is a finite convolution at every index.
The shared input may depend on previous returns. It need not be stationary.
Linearity of each channel from that input and the calibrated correspondence
of the two indices are independent hypotheses. -/
namespace OPH.RevisitFilter
open PowerSeries
noncomputable section

abbrev Signal := PowerSeries ℝ

theorem convolution (g j : Signal) (n : ℕ) :
    coeff n (g*j) = ∑ p ∈ Finset.antidiagonal n, coeff p.1 g * coeff p.2 j :=
  coeff_mul n g j

def delay (u : Signal) : Signal := X * u
def adjust (a b : ℝ) (u : Signal) : Signal := C a * u + C b * delay u

theorem delay_zero (u : Signal) : coeff 0 (delay u) = 0 := coeff_zero_X_mul u

theorem delay_next (u : Signal) (n : ℕ) :
    coeff (n+1) (delay u) = coeff n u := coeff_succ_X_mul n u

theorem sample (a b : ℝ) (u : Signal) (n : ℕ) :
    coeff n (adjust a b u) = a * coeff n u + b * coeff n (delay u) := by
  rw [adjust, map_add, coeff_C_mul, coeff_C_mul]

theorem eliminate (g h j x y : Signal) (left : x = g*j) (right : y = h*j) :
    h*x = g*y := by
  rw [left, right, mul_left_comm]

theorem adjusted (g h j x y z : Signal) (a b : ℝ) (left : x = g*j)
    (right : y = h*j) (control : z = adjust a b y) :
    g*z = adjust a b (h*x) := by
  rw [eliminate g h j x y left right, control]
  unfold adjust delay
  ring

/-- Comparisons through n need no continuation of either measured signal. -/
def through (n : ℕ) (u v : Signal) : Prop := ∀ i ≤ n, coeff i u = coeff i v

theorem prefix_product (n : ℕ) (g u v : Signal) (seen : through n u v) :
    through n (g*u) (g*v) := by
  intro i hi
  rw [convolution, convolution]
  apply Finset.sum_congr rfl
  intro p hp
  have he : p.1 + p.2 = i := Finset.mem_antidiagonal.mp hp
  have hk : p.2 ≤ n := (Nat.le_add_left _ _).trans (by rw [he]; exact hi)
  rw [seen p.2 hk]

theorem prefix_eliminate (n : ℕ) (g h j x y : Signal)
    (left : through n x (g*j)) (right : through n y (h*j)) :
    through n (h*x) (g*y) := by
  intro i hi
  rw [prefix_product n h _ _ left i hi, prefix_product n g _ _ right i hi,
    mul_left_comm h g j]

/-- A finite record at the second receiver can include a gain change
and one delayed copy. Current cancellation uses only the same prefix. -/
theorem prefix_adjusted (n : ℕ) (g h j x y z : Signal) (a b : ℝ)
    (left : through n x (g*j)) (right : through n y (h*j))
    (control : through n z (adjust a b y)) :
    through n (g*z) (adjust a b (h*x)) := by
  have fact (v : Signal) : adjust a b v = (C a + C b * X)*v := by
    unfold adjust delay
    ring
  have raw := prefix_eliminate n g h j x y left right
  have both := prefix_product n (C a + C b * X) _ _ raw
  intro i hi
  rw [prefix_product n g _ _ control i hi, fact, fact,
    mul_left_comm g (C a + C b * X) y, both i hi]

/-- Solve the two filtered equations with measured pairs (u,v) and (r,s).
For z = adjust a b y use consecutive coefficients of h*x as the two
columns, and the matching coefficients of g*z for the right hand side. -/
theorem recover (u v r s c d a b : ℝ) (rank : u*s-r*v ≠ 0)
    (first : c = a*u + b*v) (second : d = a*r + b*s) :
    a = (c*s-d*v)/(u*s-r*v) ∧ b = (u*d-r*c)/(u*s-r*v) := by
  rw [first, second]
  constructor <;> apply (eq_div_iff rank).mpr <;> ring

theorem unique (u v r s c d a b a' b' : ℝ) (rank : u*s-r*v ≠ 0)
    (first : c = a*u + b*v) (second : d = a*r + b*s)
    (first' : c = a'*u + b'*v) (second' : d = a'*r + b'*s) :
    a = a' ∧ b = b' := by
  obtain ⟨ha, hb⟩ := recover u v r s c d a b rank first second
  obtain ⟨ha', hb'⟩ := recover u v r s c d a' b' rank first' second'
  exact ⟨ha.trans ha'.symm, hb.trans hb'.symm⟩

theorem onset_rank (u : Signal) (n : ℕ)
    (before : coeff n (delay u) = 0) (arrival : coeff n u ≠ 0) :
    coeff n u * coeff (n+1) (delay u) - coeff (n+1) u * coeff n (delay u) ≠ 0 := by
  rw [delay_next, before, mul_zero, sub_zero]
  exact mul_ne_zero arrival arrival

/-- A pulse with first nonzero coefficient at k identifies the response
through N from exact outputs through N+k. Terms with earlier filter indices
are already known, and terms with later indices multiply a silent input. -/
theorem prefix_cancel (N k : ℕ) (x g h : Signal)
    (silent : ∀ i < k, coeff i x = 0) (arrival : coeff k x ≠ 0)
    (same : through (N+k) (g*x) (h*x)) : through N g h := by
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro hn
    have eq : coeff (n+k) ((g-h)*x) = 0 := by
      rw [sub_mul, map_sub, same (n+k) (Nat.add_le_add_right hn k), sub_self]
    rw [convolution, Finset.sum_eq_single (n, k)] at eq
    · change coeff n (g-h) * coeff k x = 0 at eq
      rw [map_sub] at eq
      exact sub_eq_zero.mp ((mul_eq_zero.mp eq).resolve_right arrival)
    · rintro ⟨i, j⟩ hij hne
      have add : i + j = n + k := Finset.mem_antidiagonal.mp hij
      change coeff i (g-h) * coeff j x = 0
      by_cases earlier : i < n
      · rw [map_sub, ih i earlier (earlier.le.trans hn), sub_self, zero_mul]
      · have late : j < k := by
          by_contra notLate
          apply hne
          exact Prod.ext (show i = n by omega) (show j = k by omega)
        rw [silent j late, mul_zero]
    · intro no
      exact (no (Finset.mem_antidiagonal.mpr rfl)).elim

/-- A stationary causal linear filter leaving such a pulse unchanged
agrees with the identity through every tested response coefficient. -/
theorem prefix_identity (N k : ℕ) (x h : Signal)
    (silent : ∀ i < k, coeff i x = 0) (arrival : coeff k x ≠ 0)
    (fixed : through (N+k) (h*x) x) : through N h 1 := by
  exact prefix_cancel N k x h 1 silent arrival (by rw [one_mul]; exact fixed)

assert_no_sorry prefix_cancel
assert_no_sorry prefix_identity
assert_no_sorry convolution
assert_no_sorry adjusted
assert_no_sorry prefix_eliminate
assert_no_sorry prefix_adjusted
assert_no_sorry recover
assert_no_sorry unique
assert_no_sorry onset_rank
end
end OPH.RevisitFilter
