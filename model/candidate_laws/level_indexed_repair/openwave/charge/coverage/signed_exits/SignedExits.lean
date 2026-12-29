import Mathlib.Data.Real.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.BigOperators.ModEq
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! A calibrated linear charge candidate for collector home 19 on the complete
Level 0 opening. The calibration, joint action on the six physical outlet
readings, and identification of electrically isolatable products are separate
physical premises. Positions are the three outlet pairs in increasing address
order; true is the even-address lane (32,34,36). -/
namespace OPH.SignedExits

abbrev Weights := Fin 3 → Bool → ℝ

noncomputable def meter (w : Weights) (pos neg : Fin 3 → ℕ) : ℝ :=
  ∑ i, ((pos i : ℝ) * w i true + (neg i : ℝ) * w i false)

/-- On a one-exit histogram, cyclic covariance transports its gain to the
next pair by the same real multiplier. An order-three action on a real
one-dimensional reading has no nontrivial multiplier. -/
theorem unique_signed_weights (w : Weights) {r : ℝ} (order : r ^ 3 = 1)
    (turn : ∀ i b, w (i+1) b = r * w i b)
    (exchange : ∀ i, w i false = -w i true) :
    ∃ k : ℝ, ∀ i, w i true = k ∧ w i false = -k := by
  have hf : (r - 1)*(r^2 + r + 1) = 0 := by
    calc
      _ = r^3 - 1 := by ring
      _ = 0 := by rw [order]; norm_num
  have hone : r = 1 := by
    rcases mul_eq_zero.mp hf with h | h
    · linarith
    · nlinarith [sq_nonneg (r + 1/2)]
  subst r
  have step (i : Fin 3) : w (i+1) true = w i true := by simpa using turn i true
  have h1 : w 1 true = w 0 true := step 0
  have h2 : w 2 true = w 0 true := (step 1).trans h1
  refine ⟨w 0 true, fun i => ?_⟩
  have hp : w i true = w 0 true := by
    fin_cases i <;> first | rfl | exact h1 | exact h2
  exact ⟨hp, (exchange i).trans (congrArg Neg.neg hp)⟩

/-- Divide the standard's total reading by its 162 admitted grants. Each
positive outlet counted 28 and each negative outlet counted 26. -/
theorem normalized_weights (w : Weights) {r : ℝ} (order : r ^ 3 = 1)
    (turn : ∀ i b, w (i+1) b = r * w i b)
    (exchange : ∀ i, w i false = -w i true)
    (standard : meter w (fun _ => 28) (fun _ => 26) = 162) :
    ∀ i, w i true = 27 ∧ w i false = -27 := by
  obtain ⟨k, hw⟩ := unique_signed_weights w order turn exchange
  have h : 6 * k = (162:ℝ) := by
    simp [meter, Fin.sum_univ_three, (hw 0).1, (hw 1).1, (hw 2).1,
      (hw 0).2, (hw 1).2, (hw 2).2] at standard
    linarith
  have hk : k = 27 := by linarith
  simpa [hk] using hw

/-- Register weights on the measured two-lane roster. Indices 38 and 39
encode the even- and odd-payer exit readings at the *same* passive collector. -/
def weight : Fin 40 → ℤ :=
  ![1,-1,-1,1,-1,1,1,-1,1,-1,-1,1,1,-1,1,-1,1,-1,1,-1,
    -3,3,-3,3,-3,3,-3,3,-3,3,-3,3,11,-11,11,-11,11,-11,27,-27]

/-- Three payees in native ready-side order for each of the 38 workers. -/
def payee : Fin 38 → Fin 3 → Fin 40 :=
  ![![3,11,5], ![2,10,4], ![7,13,1], ![6,12,0], ![1,17,9], ![0,16,8],
    ![9,21,3], ![8,20,2], ![5,25,7], ![4,24,6], ![15,19,1], ![14,18,0],
    ![3,23,15], ![2,22,14], ![13,29,11], ![12,28,10], ![19,27,5], ![18,26,4],
    ![11,31,17], ![10,30,16], ![7,33,23], ![6,32,22], ![21,35,13], ![20,34,12],
    ![27,33,9], ![26,32,8], ![17,37,25], ![16,36,24], ![15,35,31], ![14,34,30],
    ![29,37,19], ![28,36,18], ![25,38,21], ![24,39,20], ![23,38,29],
    ![22,39,28], ![31,38,27], ![30,39,26]]

def home (u : Fin 38) : Fin 40 := ⟨u.val, by omega⟩
def increment (u : Fin 38) (k : Fin 3) : ℤ := weight (home u) - weight (payee u k)

/-- Zero reference offset on the first side. The closing edge is checked
alongside both interior edges, so the offset is single-valued on all three sides. -/
def offset (u : Fin 38) : Fin 3 → ℤ :=
  ![0, increment u 0, increment u 0 + increment u 1]

set_option maxRecDepth 10000 in
theorem measured_table :
    (∀ i, weight i % 2 = 1) ∧
    (∀ u k, offset u (k+1) - offset u k = increment u k) ∧
    (∀ u k, offset u k % 2 = 0) ∧ weight 38 = 27 ∧ weight 39 = -27 := by
  decide

theorem increment_even (u : Fin 38) (k : Fin 3) : increment u k % 2 = 0 := by
  have h := measured_table.1 (home u)
  have h' := measured_table.1 (payee u k)
  unfold increment
  omega

/-- Payer stock drops by one, payee stock rises by one, and only the payer's
door changes. The endpoint gains can include either outlet. -/
theorem conserved_ticket (u : Fin 38) (k : Fin 3) (payerStock payeeStock : ℤ) :
    weight (home u) * (payerStock-1) + weight (payee u k) * (payeeStock+1) +
        offset u (k+1)
      = weight (home u) * payerStock + weight (payee u k) * payeeStock + offset u k := by
  have ho := measured_table.2.1 u k
  unfold increment at ho
  linarith

/-- Arbitrary finite regional sums, including signed differences in integer
holdings. Use an integer (here zero) reference for each ready-door offset. -/
def regional (region : Finset (Fin 38)) (stock : Fin 38 → ℤ) (ready : Fin 38 → Fin 3) : ℤ :=
  ∑ u ∈ region, (weight (home u) * stock u + offset u (ready u))

theorem regional_real_whole (region : Finset (Fin 38)) (stock : Fin 38 → ℤ)
    (ready : Fin 38 → Fin 3) :
    ∃ z : ℤ, (∑ u ∈ region, ((weight (home u) : ℝ) * (stock u : ℝ) +
        (offset u (ready u) : ℝ))) = (z : ℝ) := by
  exact ⟨regional region stock ready, by simp [regional]⟩

/-- All stocks count odd and rotating any door changes its offset by an even
amount. Consequently the parity of regional charge equals the parity of
regional stock, including signed differences of holdings. -/
theorem regional_parity (region : Finset (Fin 38)) (stock : Fin 38 → ℤ)
    (ready : Fin 38 → Fin 3) :
    regional region stock ready ≡ (∑ u ∈ region, stock u) [ZMOD 2] := by
  unfold regional
  apply Int.ModEq.sum
  intro u _
  have odd : weight (home u) ≡ 1 [ZMOD 2] := measured_table.1 (home u)
  have even : offset u (ready u) ≡ 0 [ZMOD 2] := measured_table.2.2.1 u (ready u)
  simpa using (odd.mul_right (stock u)).add even

/-- If no residual charge is left, two equal sharp whole readings cannot
sum to one unit, irrespective of their internal configurations or signs. -/
theorem no_equal_whole_split {left right residual : ℝ}
    (whole : ∃ n : ℤ, left = (n : ℝ)) (same : left = right)
    (nothingLeft : residual = 0) (balance : left + right + residual = 1) : False := by
  obtain ⟨n, hn⟩ := whole
  have hr : (2:ℝ) * (n : ℝ) = 1 := by linarith
  have hz : (2:ℤ) * n = 1 := by exact_mod_cast hr
  omega

end OPH.SignedExits
