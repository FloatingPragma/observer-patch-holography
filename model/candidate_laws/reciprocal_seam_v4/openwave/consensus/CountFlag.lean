import Mathlib.Analysis.SpecificLimits.Normed
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A classical comparison for a counter reporting n modulo m, clipped at L.
The ideal number law and its signed tangent are inputs. The event response
may be any function into [0,1] and is the same in both readings. Agreement
below m suffices, so the estimates in particular apply when L < m. -/

namespace ReciprocalSeam.CountFlag
noncomputable section

def mass (q : ℝ) (n : ℕ) := (1-q)*q^n
def slope (q N : ℝ) (n : ℕ) := mass q n * ((n : ℝ)-N) / (N*(1+N))

/-- Actual minus ideal, for either the probability or its signed variation. -/
def error (m L : ℕ) (event : ℕ → ℝ) (w : ℕ → ℝ) :=
  (∑' n, w n * event (min (n % m) L)) - ∑' n, w n * event (min n L)

variable {q N : ℝ}

theorem tail_mass (hq : 0 < q) (hq' : q < 1) (m : ℕ) :
    HasSum (fun n => mass q (n+m)) (q^m) := by
  have h := hasSum_geometric_of_lt_one hq.le hq'
  have nz : 1-q ≠ 0 := sub_ne_zero.mpr hq'.ne'
  convert h.mul_left ((1-q)*q^m) using 1
  · funext n
    unfold mass
    rw [pow_add]
    ring
  · field_simp

theorem tail_linear (hq : 0 < q) (hq' : q < 1) (hN : N = q/(1-q))
    (m : ℕ) (c : ℝ) :
    HasSum (fun n => mass q (n+m) * (((n+m : ℕ) : ℝ)+c))
      (q^m * (m+N+c)) := by
  have norm : ‖q‖ < 1 := by rw [Real.norm_eq_abs, abs_of_pos hq]; exact hq'
  have h := hasSum_coe_mul_geometric_of_norm_lt_one norm
  have nz : 1-q ≠ 0 := sub_ne_zero.mpr hq'.ne'
  convert (h.mul_left ((1-q)*q^m)).add
    ((tail_mass hq hq' m).mul_right (m+c)) using 1
  · funext n
    dsimp [mass]
    rw [pow_add]
    push_cast
    ring
  · rw [hN]
    field_simp
    ring

/-- A majorant on the tail controls every event. Both series converge
absolutely, including for signed weights. -/
theorem tail_bound (m L : ℕ) {event : ℕ → ℝ}
    (he : ∀ i, 0 ≤ event i ∧ event i ≤ 1)
    {w g : ℕ → ℝ} {B : ℝ} (hs : HasSum g B)
    (bound : ∀ n, |w (n+m)| ≤ g n) :
    |error m L event w| ≤ B := by
  have convergence (a : ℕ → ℕ) : Summable (fun n => w n * event (a n)) := by
    apply (summable_nat_add_iff m).mp
    apply Summable.of_norm_bounded hs.summable
    intro n
    rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (he _).1]
    exact (mul_le_of_le_one_right (abs_nonneg _) (he _).2).trans (bound n)
  have ha := convergence (fun n => min (n % m) L)
  have hb := convergence (fun n => min n L)
  unfold error
  rw [← ha.tsum_sub hb, ← (ha.sub hb).sum_add_tsum_nat_add m]
  have pre : (∑ n ∈ Finset.range m, (w n * event (min (n % m) L) -
      w n * event (min n L))) = 0 := by
    apply Finset.sum_eq_zero
    intro n hn
    rw [Nat.mod_eq_of_lt (Finset.mem_range.mp hn), sub_self]
  rw [pre, zero_add, ← Real.norm_eq_abs]
  apply tsum_of_norm_bounded hs
  intro n
  rw [Real.norm_eq_abs, ← mul_sub, abs_mul]
  have unit (i j : ℕ) : |event i - event j| ≤ 1 := by
    rw [abs_le]
    constructor <;> linarith only [(he i).1, (he i).2, (he j).1, (he j).2]
  exact (mul_le_of_le_one_right (abs_nonneg _) (unit _ _)).trans (bound n)

theorem probability (hq : 0 < q) (hq' : q < 1) (m L : ℕ)
    {event : ℕ → ℝ} (he : ∀ i, 0 ≤ event i ∧ event i ≤ 1) :
    |error m L event (mass q)| ≤ q^m := by
  apply tail_bound m L he (tail_mass hq hq' m)
  intro n
  exact (abs_of_nonneg (mul_nonneg (sub_nonneg.mpr hq'.le)
    (pow_nonneg hq.le (n+m)))).le

theorem derivative (hq : 0 < q) (hq' : q < 1) (hN : N = q/(1-q))
    (m L : ℕ) {event : ℕ → ℝ} (he : ∀ i, 0 ≤ event i ∧ event i ≤ 1) :
    |error m L event (slope q N)| ≤ q^m * (m+2*N) / (N*(1+N)) := by
  have hp : 0 < N := hN.symm ▸ div_pos hq (sub_pos.mpr hq')
  have hd : 0 < N*(1+N) := by positivity
  have h := (tail_linear hq hq' hN m N).div_const (N*(1+N))
  rw [show (m : ℝ)+N+N = m+2*N by ring] at h
  apply tail_bound m L he h
  intro n
  have hm : 0 ≤ mass q (n+m) :=
    mul_nonneg (sub_nonneg.mpr hq'.le) (pow_nonneg hq.le _)
  unfold slope
  rw [abs_div, abs_of_pos hd, abs_mul, abs_of_nonneg hm]
  apply div_le_div_of_nonneg_right _ hd.le
  apply mul_le_mul_of_nonneg_left _ hm
  exact (abs_sub _ _).trans (by rw [abs_of_pos hp, abs_of_nonneg (Nat.cast_nonneg _)])

/-- When m is at least the mean, all tail slopes are nonnegative. -/
theorem derivative_above_mean (hq : 0 < q) (hq' : q < 1) (hN : N = q/(1-q))
    (m L : ℕ) (hm : N ≤ m) {event : ℕ → ℝ}
    (he : ∀ i, 0 ≤ event i ∧ event i ≤ 1) :
    |error m L event (slope q N)| ≤ q^m * m / (N*(1+N)) := by
  have hp : 0 < N := hN.symm ▸ div_pos hq (sub_pos.mpr hq')
  have h := (tail_linear hq hq' hN m (-N)).div_const (N*(1+N))
  rw [show (m : ℝ)+N+ -N = m by ring] at h
  apply tail_bound m L he h
  intro n
  have hn : N ≤ ((n+m : ℕ) : ℝ) :=
    hm.trans (Nat.cast_le.mpr (Nat.le_add_left _ _))
  have hn' : 0 ≤ slope q N (n+m) :=
    div_nonneg (mul_nonneg (mul_nonneg (sub_nonneg.mpr hq'.le)
      (pow_nonneg hq.le _)) (sub_nonneg.mpr hn)) (by positivity)
  rw [abs_of_nonneg hn']
  simp only [slope, sub_eq_add_neg, le_refl]

/-- The geometric law factors exactly in quotient and remainder coordinates
for r < m. This also gives the corresponding algebra outside that range. -/
theorem quotient_split (hq : 0 < q) (hq' : q < 1) {m : ℕ} (hm : 0 < m)
    (k r : ℕ) :
    mass q (k*m+r) = mass q r / (1-q^m) * mass (q^m) k := by
  have hw : q^m < 1 := pow_lt_one₀ hq.le hq' hm.ne'
  have nz := (sub_pos.mpr hw).ne'
  unfold mass
  rw [pow_add, Nat.mul_comm k m, pow_mul]
  field_simp

/-- Chain rule factors for q=N/(1+N), w=q^m and mean quotient w/(1-w).
The left side is the product of the three scalar derivatives. -/
theorem quotient_slope (hq : 0 < q) (hq' : q < 1) (hN : N = q/(1-q))
    {m : ℕ} (hm : 0 < m) :
    (1-q)^2 * (m * q^(m-1)) / (1-q^m)^2 =
      m * q^m / ((1-q^m)^2 * (N*(1+N))) := by
  have hw : q^m < 1 := pow_lt_one₀ hq.le hq' hm.ne'
  have nz := (sub_pos.mpr hw).ne'
  have uq := (sub_pos.mpr hq').ne'
  have rel : N*(1+N) = q/(1-q)^2 := by
    rw [hN]
    field_simp
    ring
  have step : q^(m-1)*q = q^m := by
    rw [← pow_succ, Nat.sub_add_cancel hm]
  rw [rel]
  field_simp
  rw [← step]
  ring

/-- Full residue, without clipping. Supply the entropy chain rule for
independent remainder and quotient and the geometric entropy gradients
β and mβ. The conclusion includes the original thermal response weight. -/
theorem retained_entropy {β w dQ retained : ℝ} (m : ℕ) (hp : 0 < N) (hw : w < 1)
    (quotient : dQ = m*w / ((1-w)^2 * (N*(1+N))))
    (chain : retained + m*β*dQ = β) :
    N*(1+N)*retained = β*(N*(1+N) - (m:ℝ)^2*w/(1-w)^2) := by
  have nz := (sub_pos.mpr hw).ne'
  rw [eq_sub_of_add_eq chain, quotient]
  field_simp

assert_no_sorry quotient_split
assert_no_sorry quotient_slope
assert_no_sorry retained_entropy
assert_no_sorry tail_mass
assert_no_sorry tail_linear
assert_no_sorry tail_bound
assert_no_sorry probability
assert_no_sorry derivative
assert_no_sorry derivative_above_mean

end
end ReciprocalSeam.CountFlag
