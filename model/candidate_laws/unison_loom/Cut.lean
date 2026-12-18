import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.LocalExtr.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Fintype.Prod
import Mathlib.Data.Fintype.Fin
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-!
One eligible C–A–B–D comparison in Unison Loom. A is the lower central
address. Count each outside home's first contact, before later visits.
The mean calibration is conditional on the noiseless context. No claim
about proper area, spacetime, or an entropy bound on all hand records.
-/

namespace Loom.Cut

abbrev Opening := Bool × Bool  -- double rather than vacancy, initially at A
abbrev Bits := Bool × Bool × Bool  -- high output at A, C, D respectively

def excess (o : Opening) : ℕ := if o.1 then 2 else 0
def I₀ (o : Opening) : ℤ := if o.2 then 1 else 0
def delta (o : Opening) : ℤ := (excess o : ℤ) - 1
def initialA (o : Opening) : ℕ := if o.2 then excess o else 1

/-- Closest split when one load is single. The bit says who gets the ceiling. -/
def splitWithOne (x : ℕ) (high : Bool) : ℕ × ℕ :=
  let lo := (1 + x) / 2
  let hi := (2 + x) / 2
  if high then (hi, lo) else (lo, hi)

def gain (o : Opening) (b : Bits) : ℤ :=
  ((splitWithOne (excess o) b.1).1 : ℤ) - initialA o

/-- Outside sees far (two singles), retained by the inner home, or received. -/
def outside (partner : ℕ) (high : Bool) : Fin 3 :=
  if partner = 1 then 0 else if (splitWithOne partner high).1 = 1 then 1 else 2

def reports (o : Opening) (b : Bits) : Fin 3 × Fin 3 :=
  let p := splitWithOne (excess o) b.1
  (outside p.1 b.2.1, outside p.2 b.2.2)

def far (d : Fin 3) : ℤ := if d = 0 then 1 else 0

/-- Count distinct compatible C reports, not the unused sign at two singles. -/
def multiplicity (o : Opening) (d : Fin 3) : ℕ :=
  (Finset.univ.filter fun c : Fin 3 => ∃ b : Bits, reports o b = (c,d)).card

theorem transfer : ∀ o b, far (reports o b).2 = I₀ o + delta o * gain o b := by
  decide

def score (o : Opening) (b : Bits) : ℤ :=
  delta o * (if b.1 then 1 else -1)

theorem signed_split : ∀ o b, 2 * far (reports o b).2 - 1 = score o b := by
  decide

theorem counts : ∀ o d, multiplicity o d = if d = 0 then 2 else 1 := by
  decide

/-- Eight equiprobable triples yield four far, two retained and two received. -/
theorem fair_counts : ∀ (o : Opening) (d : Fin 3),
    (Finset.univ.filter fun b : Bits => (reports o b).2 = d).card =
      2 * multiplicity o d := by
  decide

theorem log_count (o : Opening) (d : Fin 3) :
    Real.log (multiplicity o d) = Real.log 2 * (far d : ℝ) := by
  by_cases h : d = 0 <;> simp [counts, far, h]

/-- A signed face contribution uses imaginary traces of the two blocks.
Include traversal sign and inverse area in each argument. -/
noncomputable def correction (a b : ℝ) : ℝ := (2*a - 3*b)/5

/-- Opening and closing central electric readings and the two incident loops
are conditional means. This is the scalar projection of the Loom step. -/
theorem corrected (x y a b c d f : ℝ)
    (step : y = x + f - (correction a b + correction c d)/3) :
    y - x + (correction a b + correction c d)/3 = f := by linarith

/-- J is the conditional mean of the corrected impulse on each row.
The identity works for every finite weighting, including mixtures of contexts. -/
theorem expected_log_count {Ω : Type*} [Fintype Ω] (w : Ω → ℝ)
    (o : Ω → Opening) (b : Ω → Bits) (J : Ω → ℝ)
    (calibrated : ∀ i, J i = (gain (o i) (b i) : ℝ)) :
    (∑ i, w i * Real.log (multiplicity (o i) (reports (o i) (b i)).2)) =
    Real.log 2 * ∑ i, w i * ((I₀ (o i) : ℝ) + (delta (o i) : ℝ) * J i) := by
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  rw [log_count, transfer, calibrated]
  push_cast
  ring

/-- The signed-weight comparison in cut.py differentiates a linear tilt of
the central split. With conditional fairness the tilt has mean weight one.
It is a reweighting of the same outcomes, not an extra native intervention. -/
theorem tilt_derivative {Ω : Type*} [Fintype Ω] (w : Ω → ℝ)
    (o : Ω → Opening) (b : Ω → Bits) (J : Ω → ℝ)
    (calibrated : ∀ i, J i = (gain (o i) (b i) : ℝ)) :
    HasDerivAt (fun t : ℝ => ∑ i, w i * (1 + t * score (o i) (b i)) *
        Real.log (multiplicity (o i) (reports (o i) (b i)).2))
      (Real.log 2 * ∑ i, w i * score (o i) (b i) *
        ((I₀ (o i) : ℝ) + (delta (o i) : ℝ) * J i)) 0 := by
  rw [← expected_log_count (fun i => w i * score (o i) (b i)) o b J calibrated]
  let L := fun i => Real.log (multiplicity (o i) (reports (o i) (b i)).2)
  let m := ∑ i, w i * L i
  let r := ∑ i, w i * score (o i) (b i) * L i
  have affine : (fun t : ℝ => ∑ i, w i * (1 + t * score (o i) (b i)) * L i)
      = (fun t => m + t * r) := by
    funext t
    dsimp [m, r]
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro i _
    ring
  change HasDerivAt (fun t : ℝ => ∑ i, w i * (1 + t * score (o i) (b i)) * L i) r 0
  rw [affine]
  simpa using (((hasDerivAt_id' (0 : ℝ)).mul_const r).const_add m)

noncomputable def entropy (q b d : ℝ) : ℝ :=
  -q * Real.log q - b * Real.log b - d * Real.log d

private theorem bound (p m : ℝ) (hp : 0 ≤ p) (hm : 0 < m) :
    -p * Real.log p + p * Real.log m ≤ p * Real.log 4 + m/4 - p := by
  rcases hp.eq_or_lt with h | h
  · subst p
    simp
    linarith
  have h4 : 0 < 4*p := by linarith
  have hlog := Real.log_le_sub_one_of_pos (div_pos hm h4)
  rw [Real.log_div hm.ne' h4.ne', Real.log_mul (by norm_num) h.ne'] at hlog
  have hmul := mul_le_mul_of_nonneg_left hlog h.le
  have cancel : p * (m/(4*p)) = m/4 := by field_simp
  rw [mul_sub p (m / (4*p)), cancel] at hmul
  linarith

theorem ceiling (q b d : ℝ) (hq : 0 ≤ q) (hb : 0 ≤ b) (hd : 0 ≤ d)
    (sum : q + b + d = 1) :
    entropy q b d + Real.log 2 * q ≤ Real.log 4 := by
  have u := bound b 1 hb (by norm_num)
  have v := bound d 1 hd (by norm_num)
  rw [Real.log_one] at u v
  unfold entropy
  linarith [bound q 2 hq (by norm_num), congrArg (fun z => z * Real.log 4) sum]

theorem attained :
    entropy (1/2) (1/4) (1/4) + Real.log 2 * (1/2) = Real.log 4 := by
  have h4 : Real.log 4 = 2 * Real.log 2 := by
    rw [show (4 : ℝ) = 2^2 by norm_num, Real.log_pow]
    norm_num
  unfold entropy
  rw [Real.log_div (by norm_num) (by norm_num), Real.log_div (by norm_num) (by norm_num),
      Real.log_one, h4]
  ring

open scoped Topology in
/-- If the measured mean M continues to equal the far probability along a
two-sided variation, its slope accounts for the entire entropy derivative. -/
theorem stationarity (q b d M : ℝ → ℝ) (ds dm : ℝ)
    (valid : ∀ᶠ t in 𝓝 (0 : ℝ), 0 ≤ q t ∧ 0 ≤ b t ∧ 0 ≤ d t ∧
      q t + b t + d t = 1 ∧ M t = q t)
    (fair : q 0 = 1/2 ∧ b 0 = 1/4 ∧ d 0 = 1/4 ∧ M 0 = q 0)
    (hs : HasDerivAt (fun t => entropy (q t) (b t) (d t)) ds 0)
    (hm : HasDerivAt M dm 0) :
    ds + Real.log 2 * dm = 0 := by
  have hmax : IsLocalMax
      (fun t => entropy (q t) (b t) (d t) + Real.log 2 * M t) 0 := by
    apply valid.mono
    rintro t ⟨hq,hb,hd,h1,hmq⟩
    dsimp
    rw [hmq, fair.2.2.2, fair.1, fair.2.1, fair.2.2.1, attained]
    exact ceiling _ _ _ hq hb hd h1
  exact hmax.hasDerivAt_eq_zero (hs.add (hm.const_mul _))

assert_no_sorry transfer
assert_no_sorry signed_split
assert_no_sorry counts
assert_no_sorry fair_counts
assert_no_sorry corrected
assert_no_sorry expected_log_count
assert_no_sorry tilt_derivative
assert_no_sorry stationarity

end Loom.Cut
