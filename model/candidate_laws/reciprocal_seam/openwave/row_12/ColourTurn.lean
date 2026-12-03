import Mathlib

namespace ReciprocalSeam.QuarkColourTurn

/-- The registered electric meter in units of e/3 on the distinct-label fillings.
Each occupied colour contributes one third and a lower weak stock contributes −e. -/
def chargeThirds (colours lowerWeak : ℤ) : ℤ := colours - 3 * lowerWeak

/-- The centre class of the controlled colour turn fixes the fractional part
of the calibrated charge on these fillings. -/
theorem charge_class (colours lowerWeak : ℤ) :
    (chargeThirds colours lowerWeak : ZMod 3) = (colours : ZMod 3) := by
  have unit : (3 : ZMod 3) = 0 := by decide
  simp [chargeThirds, unit]

/-- Two realizable fillings give the same centre class at different charges. -/
theorem two_colour_lifts :
    chargeThirds 2 0 = 2 ∧ chargeThirds 2 1 = -1 ∧
    (chargeThirds 2 0 : ZMod 3) = (chargeThirds 2 1 : ZMod 3) := by
  decide

abbrev ColourMatrix := Matrix (Fin 3) (Fin 3) ℂ

/-- The overlap of a coordinate antisymmetric colour pair with its
transported copy is the principal two-by-two minor of the one-stock action. -/
def pairReturn (transport : ColourMatrix) (i j : Fin 3) : ℂ :=
  transport i i * transport j j - transport i j * transport j i

/-- Multiplying any finite sequence of colour charts with real entries
gives a real matrix, including the empty route. -/
theorem route_real (route : List ColourMatrix)
    (charts : ∀ m ∈ route, ∀ i j, (m i j).im = 0) :
    ∀ i j, (route.prod i j).im = 0 := by
  induction route with
  | nil =>
    intro i j
    simp [Matrix.one_apply, apply_ite]
  | cons m rest ih =>
    have hm := charts m (List.mem_cons_self ..)
    have hr := ih (fun b hb => charts b (List.mem_cons_of_mem _ hb))
    intro i j
    simp [Matrix.mul_apply, Complex.im_sum, Complex.mul_im, hm, hr]

/-- A Ramsey Y comparison on a real coordinate pair has zero expectation
on every such route. The measured Y of the commissioned centre turn can
distinguish it from this entire chart-only family. -/
theorem pair_route_y_zero (route : List ColourMatrix)
    (charts : ∀ m ∈ route, ∀ i j, (m i j).im = 0) (i j : Fin 3) :
    (pairReturn route.prod i j).im = 0 := by
  simp [pairReturn, Complex.sub_im, Complex.mul_im, route_real route charts]

/-- Interference of the returning colour singlet with the parked reference
reads the normalized trace. Its imaginary quadrature vanishes for any finite
word of real material charts, even when its real return changes. -/
theorem singlet_route_y_zero (route : List ColourMatrix)
    (charts : ∀ m ∈ route, ∀ i j, (m i j).im = 0) :
    ((∑ i : Fin 3, route.prod i i) / (3 : ℂ)).im = 0 := by
  simp [Complex.im_sum, route_real route charts]

end ReciprocalSeam.QuarkColourTurn
