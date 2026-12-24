import Mathlib.Analysis.SpecialFunctions.Complex.Circle
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Port calibration periods in the convention of the gauge paper, prop:gauge-group.
Input: on each labelled port the two blocks of a pulse have one moving
eigenphase each, t and -t, and fixed remaining eigenvalues 1 (H = P - Q
with rank-one projectors on separate blocks). We calculate the continuous
scalar compensators of those blocks in the product cover and label their
endpoint after integer cycles. We do not assume that opposite ports run
backwards. Reversing the *parameter* changes the sign of the turn count.

The arithmetic below is standalone. It uses the representative formulas of
Screen/Z6Exact.lean and Screen/Z6Descent.lean, with colour conjugated when
changing conventions. The cycles are in calibration parameters. Neither a
spatial sweep, an observer measurement of a lift, nor a physical choice of
global gauge group follows from this calculation.
-/

namespace Loom.Period

open Real
noncomputable section

abbrev Phases := Circle × Circle × Circle

/-- Scalar factors multiplying the moving blocks g3, g2, followed by z. -/
def lift (t : ℝ) : Phases :=
  (Circle.exp (-t / 3), Circle.exp (t / 2), Circle.exp (t / 6))

theorem continuous_lift : Continuous lift := by unfold lift; fun_prop

theorem lift_zero : lift 0 = 1 := by simp [lift]

theorem lift_add (s t : ℝ) : lift (s+t) = lift s * lift t := by
  simp [lift, add_div, Circle.exp_add, mul_comm]

/-- Both compensated determinants are one. The projection recovers each
block and the sixth power of z is exactly the moving colour determinant. -/
theorem projection (t : ℝ) :
    (lift t).1 ^ 3 * Circle.exp t = 1 ∧
    (lift t).2.1 ^ 2 * Circle.exp (-t) = 1 ∧
    (lift t).2.2 ^ 2 * (lift t).1 = 1 ∧
    (lift t).2.2 ^ 3 = (lift t).2.1 ∧
    (lift t).2.2 ^ 6 = Circle.exp t := by
  unfold lift
  dsimp
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  all_goals rw [← Circle.exp_natCast_mul]
  all_goals try rw [← Circle.exp_add, ← Circle.exp_zero]
  all_goals congr 1; push_cast; ring

theorem generator :
    lift (2*π) = ((Circle.exp (2*π/3))⁻¹, Circle.exp π, Circle.exp (π/3)) ∧
    (Circle.exp π : ℂ) = -1 := by
  constructor
  · unfold lift
    rw [← Circle.exp_neg, neg_div, show 2*π/2 = π by ring, show 2*π/6 = π/3 by ring]
  · rw [Circle.coe_exp, Complex.exp_pi_mul_I]

abbrev Axes := Fin 6 → ℤ
abbrev C := ZMod 3 × ZMod 2 × ZMod 6

def W (x : Axes) : ℤ := ∑ i, x i
def single (i : Fin 6) : Axes := fun j => if j = i then 1 else 0

/-- The integer labels in the paper's product cover. -/
def deck (x : Axes) : C := (↑(-W x), ↑(W x), ↑(W x))

def root {d : ℕ} [NeZero d] (u : ZMod d) : Circle :=
  Circle.exp ((u.val : ℝ) * (2*π/d))

def phases (c : C) : Phases := (root c.1, root c.2.1, root c.2.2)

theorem root_cast (d : ℕ) [NeZero d] (k : ℤ) :
    root (k : ZMod d) = Circle.exp ((k : ℝ) * (2*π/d)) := by
  let u := (k : ZMod d)
  have hv : (d : ℤ) ∣ k - u.val := by
    apply (ZMod.intCast_zmod_eq_zero_iff_dvd _ d).mp
    rw [Int.cast_sub, Int.cast_natCast, ZMod.natCast_zmod_val, sub_self]
  obtain ⟨m, hm⟩ := hv
  have hk : (k : ℝ) = (d : ℝ)*m + u.val := by
    exact_mod_cast (sub_eq_iff_eq_add.mp hm)
  have hd : (d : ℝ) ≠ 0 := by exact_mod_cast NeZero.ne d
  symm
  apply Circle.exp_eq_exp.mpr
  refine ⟨m, ?_⟩
  rw [hk]
  change _ = (u.val : ℝ) * (2*π/d) + _
  field_simp
  ring

/-- Residue labels really give the endpoint of the continuous lift. -/
theorem endpoint (x : Axes) : lift ((W x : ℝ) * (2*π)) = phases (deck x) := by
  unfold phases deck lift
  dsimp
  rw [root_cast, root_cast, root_cast, Int.cast_neg]
  rw [show -((W x : ℝ)*(2*π))/3 = -(W x : ℝ)*(2*π/3) by ring,
      show (W x : ℝ)*(2*π)/2 = (W x : ℝ)*(2*π/2) by ring,
      show (W x : ℝ)*(2*π)/6 = (W x : ℝ)*(2*π/6) by ring]
  push_cast
  rfl

/-- Only central factors are multiplied here. Whole cycles return both
moving eigenvalues to one, so no commutation of individual ports is needed. -/
theorem compose (x : Axes) :
    ∏ i, lift ((x i : ℝ) * (2*π)) = phases (deck x) := by
  have h (s : Finset (Fin 6)) :
      ∏ i ∈ s, lift ((x i : ℝ) * (2*π)) = lift (((∑ i ∈ s, x i : ℤ) : ℝ) * (2*π)) := by
    induction s using Finset.induction_on with
    | empty => simp [lift_zero]
    | @insert i s hi ih =>
        rw [Finset.prod_insert hi, Finset.sum_insert hi, ih, Int.cast_add, add_mul, lift_add]
  exact (h Finset.univ).trans (endpoint x)

/-- The conjugate colour convention of TraceBalancedKernel.gen. -/
def relabel (c : C) : C := (-c.1, c.2.1, c.2.2)

/-- Same finite functions as Z6Descent.genPow and TraceBalancedKernel.tensorCharFun. -/
def genPow (r : ZMod 6) : C := r.val • ((1, 1, 1) : C)
def tensor (c : C) : ZMod 6 := ((2*c.1.val + 3*c.2.1.val : ℕ) : ZMod 6) + c.2.2

theorem single_axis (i : Fin 6) :
    W (single i) = 1 ∧ deck (single i) = (-1, 1, 1) ∧
    relabel (deck (single i)) = (1, 1, 1) := by
  have h : W (single i) = 1 := by simp [W, single]
  exact ⟨h, by simp [deck, h], by simp [relabel, deck, h]⟩

theorem reversal (x : Axes) : deck (-x) = -deck x := by
  have h : W (-x) = -W x := by simp [W, Finset.sum_neg_distrib]
  simp [deck, h]

/-- The representative formula of sixAxisToKernel after relabelling. -/
theorem six_axis (x : Axes) : relabel (deck x) = genPow (W x : ZMod 6) := by
  let f : ZMod 6 →+ C := {
    toFun := genPow
    map_zero' := by decide
    map_add' := by decide }
  have h : f 1 = (1, 1, 1) := by decide
  change _ = f (W x : ZMod 6)
  rw [show (W x : ZMod 6) = W x • (1 : ZMod 6) by simp, map_zsmul, h]
  simp [relabel, deck, zsmul_eq_mul]

theorem kernel_range (c : C) : tensor c = 0 ↔ ∃ x : Axes, relabel (deck x) = c := by
  have image : ∀ z : C, tensor z = 0 ↔ ∃ n : ZMod 6, genPow n = z := by decide
  rw [image c]
  constructor
  · rintro ⟨n, rfl⟩
    obtain ⟨k, rfl⟩ := ZMod.intCast_surjective n
    refine ⟨fun i => if i = 0 then k else 0, ?_⟩
    rw [six_axis]
    simp [W]
  · rintro ⟨x, rfl⟩
    exact ⟨W x, (six_axis x).symm⟩

theorem kernel (x : Axes) : deck x = 0 ↔ (6 : ℤ) ∣ W x := by
  have hz : ∀ c : C, relabel c = 0 ↔ c = 0 := by decide
  have hg : ∀ n : ZMod 6, genPow n = 0 ↔ n = 0 := by decide
  rw [← hz, six_axis, hg]
  exact ZMod.intCast_zmod_eq_zero_iff_dvd _ 6

theorem closes (x : Axes) : lift ((W x : ℝ) * (2*π)) = 1 ↔ deck x = 0 := by
  constructor
  · intro h
    have hz : Circle.exp ((W x : ℝ) * (2*π) / 6) = 1 :=
      congrArg (fun u : Phases => u.2.2) h
    obtain ⟨m, hm⟩ := Circle.exp_eq_one.mp hz
    apply (kernel x).mpr
    refine ⟨m, ?_⟩
    have hw : (W x : ℝ) = 6 * m := by
      apply mul_right_cancel₀ (show 2*π ≠ 0 by linarith [Real.pi_pos])
      linarith [hm]
    exact_mod_cast hw
  · intro h
    rw [endpoint, h]
    simp [phases, root]

/-- A common integer on all six axes plus a balanced vector is exactly
the period lattice. In particular this is a statement about whole turns. -/
theorem balanced_diagonal (x : Axes) :
    deck x = 0 ↔ ∃ k : ℤ, ∃ b : Axes, W b = 0 ∧ ∀ i, x i = k + b i := by
  rw [kernel]
  constructor
  · rintro ⟨k, hk⟩
    refine ⟨k, fun i => x i - k, ?_, fun i => by dsimp; ring⟩
    unfold W at *
    simp [Finset.sum_sub_distrib, hk]
  · rintro ⟨k, b, hb, h⟩
    refine ⟨k, ?_⟩
    unfold W at *
    simp [h, Finset.sum_add_distrib, hb]

assert_no_sorry continuous_lift
assert_no_sorry lift_zero
assert_no_sorry lift_add
assert_no_sorry projection
assert_no_sorry generator
assert_no_sorry root_cast
assert_no_sorry endpoint
assert_no_sorry compose
assert_no_sorry single_axis
assert_no_sorry reversal
assert_no_sorry six_axis
assert_no_sorry kernel_range
assert_no_sorry kernel
assert_no_sorry closes
assert_no_sorry balanced_diagonal

end
end Loom.Period
