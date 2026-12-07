import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Algebra.Ring.Commute

namespace OPH.CentralCapacity

/-- Equal locally recovered mode powers identify precisely the simultaneous
sign-change and interchange classes of the two independent winding stations. -/
theorem same_powers {a b u v : ℚ} (he : (a+b)^2 = (u+v)^2)
    (ho : (a-b)^2 = (u-v)^2) :
    (a=u ∧ b=v) ∨ (a=v ∧ b=u) ∨ (a= -v ∧ b= -u) ∨ (a= -u ∧ b= -v) := by
  rcases sq_eq_sq_iff_eq_or_eq_neg.mp he with he | he <;>
    rcases sq_eq_sq_iff_eq_or_eq_neg.mp ho with ho | ho
  · exact Or.inl ⟨by linarith, by linarith⟩
  · exact Or.inr (Or.inl ⟨by linarith, by linarith⟩)
  · exact Or.inr (Or.inr (Or.inl ⟨by linarith, by linarith⟩))
  · exact Or.inr (Or.inr (Or.inr ⟨by linarith, by linarith⟩))

/-- Squared first face increments measured from the three native response
coefficients. The two parity powers sum to the conserved total. -/
theorem launched_energy (a b : ℚ) :
    (6*a)^2 + (a+b)^2 + (6*b)^2 = 19*(a+b)^2 + 18*(a-b)^2 := by ring

/-- An autonomous update on the enrolled aperture preserves initial local
agreement for any number of free appointments, including after distant writes. -/
theorem closed_reading {X Y : Type*} (step : X → X) (localStep : Y → Y)
    (read : X → Y) (closed : ∀ x, read (step x) = localStep (read x))
    {x y : X} (same : read x = read y) (n : ℕ) :
    read (step^[n] x) = read (step^[n] y) := by
  induction n with
  | zero => exact same
  | succ n ih => simp only [Function.iterate_succ_apply', closed, ih]

/-- A positive per-port tolerance opens overlapping records whenever the
two uniform response bounds are small enough. The midpoint works at all
appointments at once, for either reader and any common observation times. -/
theorem shared_noisy_record {ι : Type*} (a b : ι → ℚ) (ε : ℚ)
    (near : ∀ i, -(2*ε) ≤ a i-b i ∧ a i-b i ≤ 2*ε) :
    ∃ m : ι → ℚ, ∀ i, (-ε ≤ m i-a i ∧ m i-a i ≤ ε) ∧
                        (-ε ≤ m i-b i ∧ m i-b i ≤ ε) := by
  refine ⟨fun i => (a i+b i)/2, ?_⟩
  intro i
  obtain ⟨h1,h2⟩ := near i
  dsimp
  constructor <;> constructor <;> linarith

end OPH.CentralCapacity
