import Mathlib.Data.Matrix.Mul
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Util.AssertNoSorry

/-! One scalar component of each observer's displacement. The measured
network must supply the spanning condition. No connectedness, propagation
time or charge calibration is inferred from a matrix identity. -/
namespace ReciprocalSeamV4.Stationary

open Matrix

variable {Site Edge Face : Type} [Fintype Site] [Fintype Edge] [Fintype Face]
variable (B : Matrix Edge Site ℝ) (C : Matrix Edge Face ℝ)

/-- The relay equations and the field projection give the same differences
on every contact when the replies span exactly the closed currents. -/
theorem relayAgreement (closed : Bᵀ * C = 0)
    (span : ∀ f : Edge → ℝ, Bᵀ *ᵥ f = 0 → ∃ t : Face → ℝ, f = C *ᵥ t)
    (d : Edge → ℝ) (z : Face → ℝ) (x : Site → ℝ)
    (relay : Bᵀ *ᵥ (B *ᵥ x) = Bᵀ *ᵥ d)
    (still : Cᵀ *ᵥ (d - C *ᵥ z) = 0) :
    d - C *ᵥ z = B *ᵥ x := by
  have adj : Cᵀ * B = 0 := by
    simpa using congrArg Matrix.transpose closed
  let f := (d - C *ᵥ z) - B *ᵥ x
  have div : Bᵀ *ᵥ f = 0 := by
    dsimp [f]
    rw [mulVec_sub, mulVec_sub, relay, mulVec_mulVec, closed]
    simp
  have curl : Cᵀ *ᵥ f = 0 := by
    dsimp [f]
    rw [mulVec_sub, still, mulVec_mulVec, adj]
    simp
  obtain ⟨t, hit⟩ := span f div
  have hf : f ⬝ᵥ f = 0 := by
    calc
      f ⬝ᵥ f = f ⬝ᵥ (C *ᵥ t) := congrArg (fun y => dotProduct f y) hit
      _ = 0 := by rw [dotProduct_mulVec, ← mulVec_transpose, curl, zero_dotProduct]
  have hz : f = 0 := by
    funext i
    have hi := (Finset.sum_eq_zero_iff_of_nonneg
      (s := Finset.univ) (f := fun j => f j * f j)
      (fun j _ => mul_self_nonneg (f j))).mp hf i (Finset.mem_univ i)
    simpa using hi
  exact sub_eq_zero.mp hz

/-- No free field write changes the indicated measurement. The face
increment includes the step size and may depend on all earlier writes. -/
theorem stillReading (a e : Edge → ℝ) (t : Face → ℝ)
    (still : Cᵀ *ᵥ a = 0) :
    a ⬝ᵥ (e + C *ᵥ t) = a ⬝ᵥ e := by
  rw [dotProduct_add, dotProduct_mulVec, ← mulVec_transpose, still]
  simp

/-- Recover a tagged unit's displacement from the field difference f.
The other sources on the compared preparations must cancel. -/
theorem locate [DecidableEq Site] (x : Site → ℝ) (a f : Edge → ℝ)
    (i j : Site) (agreement : a = B *ᵥ x)
    (charge : Bᵀ *ᵥ f = Pi.single i 1 - Pi.single j 1) :
    -(f ⬝ᵥ a) = x j - x i := by
  rw [agreement, dotProduct_mulVec, ← mulVec_transpose, charge, sub_dotProduct]
  simp

assert_no_sorry relayAgreement
assert_no_sorry stillReading
assert_no_sorry locate

omit [Fintype Edge] in
/-- Two distinct receiving links with equal signed face replies cannot
separate the incident pulse at any subsequent free write. -/
theorem equalSignals (i j : Edge) (same : C i = C j)
    (e : ℕ → Edge → ℝ) (u : ℕ → Face → ℝ)
    (start : e 0 i = e 0 j)
    (update : ∀ n, e (n+1) = e n + C *ᵥ u n)
    (n : ℕ) : e n i = e n j := by
  induction n with
  | zero => exact start
  | succ n ih =>
    rw [update, Pi.add_apply, Pi.add_apply, ih]
    exact congrArg (fun row => e n j + dotProduct row (u n)) same

assert_no_sorry equalSignals

end ReciprocalSeamV4.Stationary

