import Std

/-! A finite observer's two readings do not fix the transfer calibration.
    The statements use rational readings and require no cosmological chart. -/
namespace Spindle.ClockDrift

/-- A hand advance t, electric kick b, relative gain g and scale a
    must satisfy this relation under the proposed optical interpretation. -/
def agrees (t b g a : Rat) : Prop := b * a = g * t

/-- Reinterpreting both readings with a common multiplier at each
    interval preserves every observed pair, even for a nonconstant multiplier. -/
theorem rescale {ι : Type} (t b g a f : ι → Rat) (h : ∀ i, agrees (t i) (b i) (g i) (a i)) :
    ∀ i, agrees (t i) (b i) (f i * g i) (f i * a i) := by
  intro i
  have hi := h i
  unfold agrees at *
  grind

/-- With one gain the two observed pairs fix the relative scales by
    cross multiplication, even though neither observer needs a time zero. -/
theorem compare (x y b c g a d : Rat) (h : agrees x b g a) (k : agrees y c g d) :
    (c * x) * d = (b * y) * a := by
  unfold agrees at *
  grind

/-- Even equal interval integrals need not select a direction of change
    inside them. Reversed ramp and different second differences are possible. -/
theorem hiddenDrift (x y dt : Rat) :
    dt*(x-y) + dt*x + dt*(x+y) = dt*(x+y) + dt*x + dt*(x-y) ∧
    dt*(x+y) + dt*(x-2*y) + dt*(x+y) = dt*x + dt*x + dt*x ∧
    (x+y) - 2*(x-2*y) + (x+y) = 6*y := by
  grind

/-- Any proposed positive scales can explain positive rational observations
    if the relative instrument gain is free to vary. -/
theorem arbitrary {ι : Type} (t b a : ι → Rat) (ht : ∀ i, 0 < t i)
    (hb : ∀ i, 0 < b i) (ha : ∀ i, 0 < a i) :
    ∃ g : ι → Rat, (∀ i, 0 < g i) ∧ ∀ i, agrees (t i) (b i) (g i) (a i) := by
  refine ⟨fun i => (b i * a i) / t i, ?_, ?_⟩
  · intro i
    change 0 < (b i * a i) / t i
    rw [Rat.div_def]
    exact Rat.mul_pos (Rat.mul_pos (hb i) (ha i)) (Rat.inv_pos.mpr (ht i))
  · intro i
    unfold agrees
    have hn : t i ≠ 0 := by
      have := ht i
      grind
    exact (Rat.div_mul_cancel hn).symm

end Spindle.ClockDrift
