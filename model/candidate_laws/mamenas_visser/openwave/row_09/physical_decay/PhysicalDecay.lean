import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic

namespace OPH.PhysicalDecay

/-- A cold stock is used once per comparison opportunity. -/
theorem fresh_survival (s : ℕ → ℚ) (start : s 0 = 1)
    (next : ∀ n, s (n + 1) = s n / 2) (n : ℕ) : s n = (1 / 2) ^ n := by
  induction n with
  | zero => simpa using start
  | succ n ih => rw [next, ih, pow_succ]; ring

/-- Twice the energy lost by pair averaging is the squared complex difference.
The real and imaginary parts can be read by the two relative-path quadratures. -/
theorem pair_loss (a b c d : ℝ) :
    2 * ((a^2 + b^2 + c^2 + d^2) -
      2 * (((a+c)/2)^2 + ((b+d)/2)^2)) = (a-c)^2 + (b-d)^2 := by
  ring

/-- Ordered detector contacts act first at the head of the word. -/
def follow {I X : Type*} (T : I → X → X) : List I → X → X
  | [], x => x
  | i :: tail, x => follow T tail (T i x)

theorem word_nonincreasing {I X : Type*} (T : I → X → X) (E : X → ℝ)
    (step : ∀ i x, E (T i x) ≤ E x) (w : List I) (x : X) :
    E (follow T w x) ≤ E x := by
  induction w generalizing x with
  | nil => exact le_rfl
  | cons i tail ih => exact (ih (T i x)).trans (step i x)

/-- Equal norm at the end implies that nothing ever changed in the whole word. -/
theorem equality_fixes_word {I X : Type*} (T : I → X → X) (E : X → ℝ)
    (step : ∀ i x, E (T i x) ≤ E x)
    (rigid : ∀ i x, E (T i x) = E x → T i x = x)
    (w : List I) (x : X) (saved : E (follow T w x) = E x) :
    follow T w x = x ∧ ∀ i ∈ w, T i x = x := by
  induction w generalizing x with
  | nil => simp [follow]
  | cons i tail ih =>
    change E (follow T tail (T i x)) = E x at saved
    have hf : E x ≤ E (T i x) :=
      saved ▸ word_nonincreasing T E step tail (T i x)
    have hi : T i x = x := rigid i x (le_antisymm (step i x) hf)
    rw [hi] at saved
    obtain ⟨hend, heach⟩ := ih x saved
    refine ⟨?_, ?_⟩
    · simpa only [follow, hi] using hend
    · intro j hj
      rcases List.mem_cons.mp hj with h | h
      · simpa only [h] using hi
      · exact heach j h

/-- A nonzero measured eigenmode with unit-modulus phase can only stand still. -/
theorem peripheral_phase {I V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]
    (T : I → V → V) (step : ∀ i x, ‖T i x‖ ≤ ‖x‖)
    (rigid : ∀ i x, ‖T i x‖ = ‖x‖ → T i x = x)
    (w : List I) (x : V) (nonzero : x ≠ 0) (z : ℂ) (unit : ‖z‖ = 1)
    (phase : follow T w x = z • x) : z = 1 := by
  have saved : ‖follow T w x‖ = ‖x‖ := by rw [phase, norm_smul, unit, one_mul]
  have fix := (equality_fixes_word T (fun v => ‖v‖) step rigid w x saved).1
  have h : (z - 1) • x = 0 := by rw [sub_smul, one_smul, ← phase, fix, sub_self]
  exact sub_eq_zero.mp ((smul_eq_zero.mp h).resolve_right nonzero)

end OPH.PhysicalDecay
