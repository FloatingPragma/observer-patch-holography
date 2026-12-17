import ObserverPatchHolography.EinsteinBranch.Entropy
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Util.AssertNoSorry

/-! Fixed 19-answer reader. The private routing label is hidden. The edge
factor counts only the terminal independent fair words in the public bin. -/
namespace V5Common.Sky.Tangent

open OPH.EinsteinBranch
noncomputable section

/-- Five groups of equal rows, retaining all nineteen public labels. -/
abbrev Bin := Fin 4 ⊕ Fin 2 ⊕ Fin 3 ⊕ Fin 4 ⊕ Fin 6

def groups {α : Type} (a b c d e : α) : Bin → α :=
  Sum.elim (fun _ => a) <| Sum.elim (fun _ => b) <|
    Sum.elim (fun _ => c) <| Sum.elim (fun _ => d) (fun _ => e)

def dim : Bin → ℕ := groups 8 8 2 1 1

/-- Counts of private routing words for inputs blank, plus and minus. -/
def router (b a c : ℝ) : Bin → ℝ :=
  groups ((b + 8*a)/32) (8*b/32) (2*b/32) (8*c/32) (b/32)

def prob (q z : ℝ) := router (1-q) (q*(1+z)/2) (q*(1-z)/2)

def data {α : Type} (m : α → ℕ) (p : α → ℝ) : CentralSectorData α where
  probability := p
  blockEntropy := fun _ => 0
  edgeDim := m

theorem counts : Fintype.card Bin = 19 ∧ ∑ i, dim i = 64 := by
  norm_num [Bin, dim, groups, Fintype.sum_sum_type]

theorem total (b a c : ℝ) : ∑ i, router b a c i = b + a + c := by
  simp [router, groups, Fintype.sum_sum_type]
  ring

theorem mass (q z : ℝ) : ∑ i, prob q z i = 1 := by
  unfold prob
  rw [total]
  ring

theorem positive (i : Bin) : 0 < (dim i : ℝ) := by
  rcases i with i | i | i | i | i <;> norm_num [dim, groups]

theorem reference (i : Bin) : prob (1/2) (3/4) i = (dim i : ℝ)/64 := by
  rcases i with i | i | i | i | i <;> norm_num [prob, router, dim, groups]

theorem capacity (q z : ℝ) :
    edgeEntropy (data dim (prob q z)) =
    (33/16 + q*(3*z/2-9/16))*Real.log 2 := by
  have l : Real.log 8 = 3*Real.log 2 := by
    rw [show (8:ℝ)=2^(3:ℕ) by norm_num, Real.log_pow]
    norm_num
  simp [data, prob, router, dim, groups, edgeEntropy, Fintype.sum_sum_type, l]
  ring

theorem tangent (q x y z : ℝ) :
    edgeEntropy (data dim (prob q z)) =
      (33/16 + q*(x^2+y^2+z^2) - q*(x^2+y^2+(z-3/4)^2))*Real.log 2 := by
  rw [capacity]
  ring

/-- The central Shannon part is in the observer's bulk entropy. -/
def term (m : ℕ) (p : ℝ) := -(p*Real.log p) + p*Real.log (m : ℝ)

theorem terms {α : Type} [Fintype α] (m : α → ℕ) (p : α → ℝ) :
    bulkEntropy (data m p) + edgeEntropy (data m p) = ∑ i, term (m i) (p i) := by
  simp [data, term, bulkEntropy, shannonTerm, edgeEntropy,
    Finset.sum_add_distrib, Finset.sum_neg_distrib]

theorem single_rate {p : ℝ → ℝ} {d : ℝ} {m : ℕ}
    (hm : 0 < (m:ℝ)) (hp : HasDerivAt p d 0) (ref : p 0 = (m:ℝ)/64) :
    HasDerivAt (fun t => term m (p t)) ((Real.log 64-1)*d) 0 := by
  have hn : p 0 ≠ 0 := by rw [ref]; positivity
  have hlog : Real.log (p 0) = Real.log (m:ℝ) - Real.log 64 := by
    rw [ref, Real.log_div hm.ne' (by norm_num)]
  unfold term
  convert (hp.mul (hp.log hn)).neg.add (hp.mul_const (Real.log (m:ℝ))) using 1
  rw [hlog]
  field_simp
  ring

/-- Any normalized differentiable path through the same maximum. No
restriction to changes in q or in a single polar contrast. -/
theorem stationary {α : Type} [Fintype α] {m : α → ℕ} {p : ℝ → α → ℝ}
    (hm : ∀ i, 0 < (m i : ℝ))
    (ref : ∀ i, p 0 i = (m i : ℝ)/64)
    (norm : ∀ t, ∑ i, p t i = 1)
    (diff : ∀ i, DifferentiableAt ℝ (fun t => p t i) 0) :
    HasDerivAt (fun t => bulkEntropy (data m (p t)) +
      edgeEntropy (data m (p t))) 0 0 := by
  let d := fun i => deriv (fun t => p t i) 0
  have dp (i : α) : HasDerivAt (fun t => p t i) (d i) 0 := (diff i).hasDerivAt
  have h : HasDerivAt (fun t => ∑ i, p t i) (∑ i, d i) 0 :=
    HasDerivAt.fun_sum fun i _ => dp i
  simp_rw [norm] at h
  have hd : ∑ i, d i = 0 := h.unique (hasDerivAt_const (0:ℝ) (1:ℝ))
  have hs : HasDerivAt (fun t => ∑ i, term (m i) (p t i))
        (∑ i, (Real.log 64 - 1)*d i) 0 :=
    HasDerivAt.fun_sum fun i _ => single_rate (hm i) (dp i) (ref i)
  rw [← Finset.mul_sum, hd, mul_zero] at hs
  simp_rw [terms]
  exact hs

theorem single_bound {m : ℕ} {p : ℝ} (hm : 0 < (m:ℝ)) (hp : 0 ≤ p) :
    term m p ≤ (m:ℝ)/64 - p + p*Real.log 64 := by
  rcases hp.eq_or_lt with h | h
  · rw [← h]
    simp [term]
    positivity
  have f := mul_le_mul_of_nonneg_left
      (Real.log_le_sub_one_of_pos (show 0 < (m:ℝ)/64/p by positivity)) hp
  rw [Real.log_div (by positivity) h.ne',
      Real.log_div hm.ne' (by norm_num)] at f
  have cancel : p * ((m:ℝ)/64/p - 1) = (m:ℝ)/64-p := by
    field_simp
  rw [cancel] at f
  unfold term
  linarith

/-- The entropy maximum also bounds redistributions outside the router family. -/
theorem upper {p : Bin → ℝ} (hp : ∀ i, 0 ≤ p i) (norm : ∑ i, p i = 1) :
    bulkEntropy (data dim p) + edgeEntropy (data dim p) ≤ Real.log 64 := by
  have hd : ∑ i, (dim i : ℝ) = (64:ℝ) := by exact_mod_cast counts.2
  rw [terms]
  have h := Finset.sum_le_sum (s := Finset.univ) (fun i _ => single_bound (positive i) (hp i))
  have hs : ∑ i, (dim i:ℝ)/64 = 1 := by
    simp_rw [div_eq_mul_inv]
    rw [← Finset.sum_mul, hd]
    norm_num
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.sum_mul,
      hs, norm, sub_self, zero_add, one_mul] at h
  exact h

theorem maximum :
    bulkEntropy (data dim (prob (1/2) (3/4))) +
    edgeEntropy (data dim (prob (1/2) (3/4))) = Real.log 64 := by
  rw [terms]
  calc
    _ = ∑ i, prob (1/2) (3/4) i * Real.log 64 := by
      apply Finset.sum_congr rfl
      intro i _
      rw [term, reference, Real.log_div (positive i).ne' (by norm_num)]
      ring
    _ = _ := by rw [← Finset.sum_mul, mass, one_mul]

assert_no_sorry upper
assert_no_sorry maximum

theorem regular {q z : ℝ → ℝ} (hq : DifferentiableAt ℝ q 0)
    (hz : DifferentiableAt ℝ z 0) (i : Bin) :
    DifferentiableAt ℝ (fun t => prob (q t) (z t) i) 0 := by
  have hb := (differentiableAt_const (1:ℝ)).sub hq
  have ha := (hq.mul ((differentiableAt_const (1:ℝ)).add hz)).div_const (2:ℝ)
  have hc := (hq.mul ((differentiableAt_const (1:ℝ)).sub hz)).div_const (2:ℝ)
  rcases i with i | i | i | i | i
  · exact (hb.add (ha.const_mul 8)).div_const 32
  · exact (hb.const_mul 8).div_const 32
  · exact (hb.const_mul 2).div_const 32
  · exact (hc.const_mul 8).div_const 32
  · exact hb.div_const 32

theorem square_rate {x : ℝ → ℝ} (dx : DifferentiableAt ℝ x 0) (hx : x 0 = 0) :
    HasDerivAt (fun t => (x t)^2) 0 0 := by
  convert dx.hasDerivAt.pow 2 using 1
  simp [hx]

theorem area_rate {q x y z : ℝ → ℝ}
    (hq : DifferentiableAt ℝ q 0) (hx : DifferentiableAt ℝ x 0)
    (hy : DifferentiableAt ℝ y 0) (hz : DifferentiableAt ℝ z 0)
    (q₀ : q 0 = 1/2) (x₀ : x 0 = 0) (y₀ : y 0 = 0) (z₀ : z 0 = 3/4) :
    HasDerivAt (fun t => bulkEntropy (data dim (prob (q t) (z t))) +
      (q t*((x t)^2 + (y t)^2 + (z t)^2))*Real.log 2) 0 0 := by
  have sta := stationary (p := fun t => prob (q t) (z t)) positive
      (by intro i; simp only [q₀, z₀]; exact reference i)
      (fun t => mass (q t) (z t)) (regular hq hz)
  have dz : DifferentiableAt ℝ (fun t => z t - 3/4) 0 := hz.sub_const _
  have err := ((square_rate hx x₀).add (square_rate hy y₀)).add
    (square_rate dz (by simp [z₀]))
  have correction := ((hq.hasDerivAt.mul err).sub_const (33/16)).mul_const (Real.log 2)
  convert sta.add correction using 1
  · funext t
    simp only [Pi.add_apply, Pi.mul_apply]
    rw [tangent (q t) (x t) (y t) (z t)]
    ring
  · simp [x₀, y₀, z₀]

assert_no_sorry capacity
assert_no_sorry tangent
assert_no_sorry stationary
assert_no_sorry area_rate
#print axioms area_rate

/-- First variation of the private-word capacity in natural units. -/
theorem capacity_rate {q z : ℝ → ℝ} {dq dz : ℝ}
    (hq : HasDerivAt q dq 0) (hz : HasDerivAt z dz 0)
    (q₀ : q 0 = 1/2) (z₀ : z 0 = 3/4) :
    HasDerivAt (fun t => edgeEntropy (data dim (prob (q t) (z t))))
      ((9*dq/16 + 3*dz/4)*Real.log 2) 0 := by
  simp_rw [capacity]
  have h := (((hz.const_mul 3).div_const 2).sub_const (9/16))
  convert ((hq.mul h).const_add (33/16)).mul_const (Real.log 2) using 1
  simp only [q₀, z₀]
  ring

/-- Resolving the complete 64-word outcome also gives stationarity
at a uniform word distribution, even for changes within a visible bin.
A further nonuniform controller record is outside this assertion. -/
theorem all_words {p : ℝ → Fin 64 → ℝ}
    (ref : ∀ i, p 0 i = 1/64)
    (norm : ∀ t, ∑ i, p t i = 1)
    (diff : ∀ i, DifferentiableAt ℝ (fun t => p t i) 0) :
    HasDerivAt (fun t => -∑ i, p t i * Real.log (p t i)) 0 0 := by
  have h := stationary (m := fun _ => 1) (p := p)
    (by intro i; norm_num) (by simpa using ref) norm diff
  simpa [data, shannonTerm, bulkEntropy, edgeEntropy] using h

assert_no_sorry capacity_rate
assert_no_sorry all_words
#print axioms capacity_rate
#print axioms stationary

end
end V5Common.Sky.Tangent
