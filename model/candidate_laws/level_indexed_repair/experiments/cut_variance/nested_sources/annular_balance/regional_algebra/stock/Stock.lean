import Mathlib.Algebra.BigOperators.Field
import Mathlib.Analysis.SpecialFunctions.BinaryEntropy
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A group of distinguishable interior reports shares one donor. Conditional
on that donor its N native joint completions are equiprobable. A report with
d completions therefore has overall probability t*d/N at exposure t. -/
namespace OPH.RegionalStock

open scoped BigOperators

noncomputable def groupStock {ι : Type*} (s : Finset ι) (d : ι → ℝ) (N t : ℝ) : ℝ :=
  ∑ i ∈ s, (Real.negMulLog (t*(d i/N)) + t*(d i/N)*Real.log (d i))

/-- Grouping different numbers of completions into the interior reports
redistributes entropy and openness, preserving their sum. -/
theorem grouped_stock {ι : Type*} (s : Finset ι) (d : ι → ℝ) (N t : ℝ)
    (hN : 0 < N) (positive : ∀ i ∈ s, 0 < d i) (total : ∑ i ∈ s, d i = N) :
    groupStock s d N t = Real.negMulLog t + t*Real.log N := by
  have unit : ∑ i ∈ s, d i / N = 1 := by
    rw [← Finset.sum_div, total, div_self hN.ne']
  unfold groupStock
  calc
    _ = ∑ i ∈ s, (d i/N)*(Real.negMulLog t + t*Real.log N) := by
      apply Finset.sum_congr rfl
      intro i hi
      rw [Real.negMulLog_mul]
      simp only [Real.negMulLog, Real.log_div (positive i hi).ne' hN.ne']
      ring
    _ = _ := by rw [← Finset.sum_mul, unit, one_mul]

/-- The entropy plus openness reaches log(2N) precisely when the donor odds
are even, independently of how each set of completions is grouped. -/
theorem two_donor_deficit {ι κ : Type*} (s : Finset ι) (u : Finset κ)
    (d : ι → ℝ) (f : κ → ℝ) (N p : ℝ) (hN : 0 < N)
    (hd : ∀ i ∈ s, 0 < d i) (hf : ∀ i ∈ u, 0 < f i)
    (ns : ∑ i ∈ s, d i = N) (nu : ∑ i ∈ u, f i = N) :
    Real.log (2*N) - (groupStock s d N (1-p) + groupStock u f N p) =
      Real.log 2 - Real.binEntropy p := by
  rw [grouped_stock s d N (1-p) hN hd ns, grouped_stock u f N p hN hf nu,
      Real.log_mul (by norm_num) hN.ne', Real.binEntropy_eq_negMulLog_add_negMulLog_one_sub]
  ring

/-- With fixed within-donor counts, K₀ and K₃ are the conditional means of
log d. At the counted point, the full interior and outside openness have
opposite exposure derivatives regardless of the grouping of completions. -/
theorem counted_slopes (N K₀ K₃ : ℝ) :
    HasDerivAt (fun p : ℝ => Real.binEntropy p + Real.log N - ((1-p)*K₀+p*K₃))
      (K₀-K₃) (1/2) ∧
    HasDerivAt (fun p : ℝ => (1-p)*K₀+p*K₃) (K₃-K₀) (1/2) := by
  let q : ℝ := 1/2
  have h : HasDerivAt Real.binEntropy 0 q := by
    have hq := Real.hasDerivAt_binEntropy (p:=q) (by norm_num [q]) (by norm_num [q])
    rwa [show 1-q=q by dsimp [q]; ring, sub_self] at hq
  have opp := (hasDerivAt_const q (1:ℝ)).sub (hasDerivAt_id q)
  have k := (opp.mul_const K₀).add ((hasDerivAt_id q).mul_const K₃)
  constructor
  · convert (h.add_const (Real.log N)).sub k using 1
    ring
  · convert k using 1
    ring

/-- On opening 1502, donor 0 has two reports with four completions each and
donor 3 has four with two each. At equal exposure the interior gains exactly
the openness that is lost. -/
theorem opening1502_slopes :
    HasDerivAt (fun p : ℝ => Real.binEntropy p + (1-p)*Real.log 2 + p*Real.log 4)
      (Real.log 2) (1/2) ∧
    HasDerivAt (fun p : ℝ => (1-p)*Real.log 4 + p*Real.log 2)
      (-Real.log 2) (1/2) := by
  let q : ℝ := 1/2
  have h : HasDerivAt Real.binEntropy 0 q := by
    have hq := Real.hasDerivAt_binEntropy (p:=q) (by norm_num [q]) (by norm_num [q])
    rwa [show 1-q=q by dsimp [q]; ring, sub_self] at hq
  have opp := (hasDerivAt_const q (1:ℝ)).sub (hasDerivAt_id q)
  have four : Real.log 4 = 2 * Real.log 2 := by
    rw [show (4:ℝ)=2^2 by norm_num, Real.log_pow]
    norm_num
  constructor
  · convert ((h.add (opp.mul_const (Real.log 2))).add
      ((hasDerivAt_id q).mul_const (Real.log 4))) using 1
    rw [four]
    ring
  · convert ((opp.mul_const (Real.log 4)).add
      ((hasDerivAt_id q).mul_const (Real.log 2))) using 1
    rw [four]
    ring

/-- Difference of conditional mean readings of the recorded 20-launch
first-exit door count, with uniform backgrounds within each donor. -/
noncomputable def doorSlope (F : ℕ → ℝ) : ℝ :=
  (4*F 6+2*F 7+2*F 8)/8 - (4*F 6+4*F 7)/8

theorem door_slope (F : ℕ → ℝ) : doorSlope F = (F 8 - F 7)/4 := by
  unfold doorSlope
  ring

theorem door_openness_error (F : ℕ → ℝ) (rising : F 7 ≤ F 8) :
    0 ≤ doorSlope F ∧ Real.log 2 ≤ |doorSlope F - (-Real.log 2)| := by
  have h : 0 ≤ doorSlope F := by rw [door_slope]; linarith
  have l : 0 < Real.log 2 := Real.log_pos (by norm_num)
  refine ⟨h, ?_⟩
  rw [abs_of_nonneg (by linarith : 0 ≤ doorSlope F - (-Real.log 2))]
  linarith

assert_no_sorry grouped_stock
assert_no_sorry two_donor_deficit
assert_no_sorry counted_slopes
assert_no_sorry opening1502_slopes
assert_no_sorry door_slope
assert_no_sorry door_openness_error
end OPH.RegionalStock
