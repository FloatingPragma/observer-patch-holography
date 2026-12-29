import Screen.ExteriorSelection

/-! Which electric assignment would the measured D-to-X ratio select?
Electric charges in thirds of e. The detector-to-electric conversion and
single-product coverage are hypotheses. The field table contains no family mass. -/

namespace OPH.CatchCharge

/-- D has charge −d in thirds, with no one-cell hypothesis at D. X has
one sharp charge from the exterior roster. The observed ratio is three.
The same conclusion already follows from a strict measured ratio above two. -/
theorem sharp_ratio {d x : ℤ} (hd : 0 < d) (one : -3 ≤ x)
    (ratio : 2*d < -x) : d=1 ∧ x= -3 := by omega

theorem measured_ratio {d x : ℤ} (hd : 0 < d) (one : -3 ≤ x)
    (measured : x = -3*d) : d=1 ∧ x= -3 := sharp_ratio hd one (by omega)

/-- In the one-cell occupation basis, this extremal charge has no colour
occupations and the lower weak level is occupied. -/
theorem occupancy {c l : ℤ} (hc : 0 ≤ c) (hl : l=0 ∨ l=1)
    (q : c-3*l= -3) : c=0 ∧ l=1 := by omega

open OPH.ExteriorSelection

/-- In the committed exterior table these are exactly the bottom of L and
the negatively charged weak singlet. The weak coordinate is 2 T3. -/
theorem field_rows : ∀ i : Fin 10, ∀ m : Fin 3,
    let n : ℤ := (m.val : ℤ) - 1
    ((weakDim i = 1 ∧ n=0) ∨ (weakDim i = 2 ∧ (n= -1 ∨ n=1))) →
    3*n + charge i = -6 →
    (i=9 ∧ n= -1 ∨ i=7 ∧ n=0) ∧ colorDim i=1 := by decide +kernel

/-- Allow arbitrary mixtures within the one-product roster. If the rest
of the population has fraction f and every such charge is at least −2
thirds, mean charge is at least −3+f. A measured excess ε bounds f. -/
theorem mixture {d ε f q : ℝ} (hd : 1 ≤ d) (reported : q ≤ -3*d+ε)
    (floor : -3+f ≤ q) : f ≤ ε := by linarith

/-- Explicit alternative if the one-product premise is dropped. Three
separate charges matching D give the same total at X at every scale. -/
theorem three_products (d : ℤ) : (-d)+(-d)+(-d) = -3*d := by omega

end OPH.CatchCharge
