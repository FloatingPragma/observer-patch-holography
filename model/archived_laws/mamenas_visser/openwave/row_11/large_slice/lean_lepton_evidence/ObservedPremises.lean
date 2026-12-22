import ColdGraph
import CurrentAttachment
import ExchangeSpectroscopy
import Mathlib.Tactic

namespace OPH.MamenasVisser.ObservedPremises

/-- Outward-rounded witness integers from the six pairs in the replay receipt. -/
noncomputable def parentUpper (i : Fin 6) : ℝ :=
  ![626166, 790162, 790162, 790162, 686397, 1177254] i / 1000000

noncomputable def clearLower (i : Fin 6) : ℝ :=
  ![1887998, 1973344, 1822930, 1610407, 1801079, 2844457] i / 1000000

theorem collector_margin (i : Fin 6) : (820245 : ℝ) / 1000000 ≤
    clearLower i - parentUpper i := by
  fin_cases i <;> norm_num [parentUpper, clearLower]

/-- The registered clock bounds imply a positive work input under the
    declared additive energy balance on any of the six receiver pairs. -/
theorem collector_work (i : Fin 6) (parent daughter neutral work : ℝ)
    (readDrop : parent - daughter ≤ parentUpper i)
    (readProducts : clearLower i ≤ neutral)
    (balance : parent + work = daughter + neutral) :
    (820245 : ℝ) / 1000000 ≤ work :=
  (collector_margin i).trans
    (ColdGraph.work_floor parent daughter (parentUpper i) neutral (clearLower i) work
        readDrop readProducts balance)

/-- On the two measured terminal sector labels, every linear excess reader
    vanishes for an all-clear arrival relative to the clear host. -/
theorem clear_terminal_excess {W : Type*} [AddCommGroup W] [Module ℝ W]
    (reader : (Fin 2 → ℝ) →ₗ[ℝ] W) : reader (0 - 0) = 0 :=
  CurrentAttachment.source_zero_all_linear_readers reader 0 0 rfl

/-- On the same pair the unconditional sign sum is blind to the cross terms.
    Keeping the existing sign distinguishes the two effects. -/
theorem signed_and_pooled {R : Type*} [Ring R] (s x : R) :
    ((1+s)*x*(1+s) + (1-s)*x*(1-s) = 2*(x+s*x*s)) ∧
    ((1+s)*x*(1+s) - (1-s)*x*(1-s) = 2*(s*x+x*s)) :=
  ⟨ExchangeSpectroscopy.unread_branches s x, ExchangeSpectroscopy.signed_branches s x⟩

/-- Coherent pointer readout in the complementary basis gives two opposite
    joint contrasts. A passive common label leaves the full contrast. -/
theorem complementary_pointer (stay travel : ℝ) :
    ((stay+travel)^2-(stay-travel)^2 = 4*stay*travel) ∧
    (((stay+travel)^2-(stay-travel)^2)/2 = 2*stay*travel) ∧
    (((stay-travel)^2-(stay+travel)^2)/2 = -2*stay*travel) := by
  constructor
  · ring
  constructor <;> ring

end OPH.MamenasVisser.ObservedPremises
