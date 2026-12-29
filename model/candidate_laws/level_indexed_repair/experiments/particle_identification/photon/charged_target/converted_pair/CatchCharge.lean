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

/-- Conditional integer gains on the two X outlets: one sum from the restored
turn, and residue zero at the actual first payee. Of all compatible gains
the pair (−3,−5) uniquely minimizes their largest magnitude. -/
theorem outlet_bound {a b : ℤ} (turn : a+b= -8) (residue : a % 3=0) :
    5 ≤ max |a| |b| ∧ (max |a| |b| ≤ 5 ↔ a= -3 ∧ b= -5) := by
  constructor
  · by_contra! small
    have ha := lt_of_le_of_lt (le_max_left |a| |b|) small
    have hb := lt_of_le_of_lt (le_max_right |a| |b|) small
    rw [abs_lt] at ha hb
    omega
  · constructor
    · intro h
      have ha := (abs_le.mp (le_trans (le_max_left |a| |b|) h))
      have hb := (abs_le.mp (le_trans (le_max_right |a| |b|) h))
      omega
    · rintro ⟨rfl,rfl⟩
      norm_num

/-- Full transport at the first paid outlet is possible exactly at gain −3,
given a common probe at X on the filled and vacant openings. -/
theorem whole_handoff {a b : ℤ} (turn : a+b= -8) :
    -3-a=0 ↔ a= -3 ∧ b= -5 := by omega

/-- Absolute *sharp total* charges measured in integer thirds. The
smaller nonzero B charge fixes a lower bound on D without any one-cell
assumption on B or D. Each product can contribute at most three thirds. -/
theorem smaller_standard {b d x n : ℤ}
    (hb : 0 < b) (small : b < d) (ratio : 3*d < 2*x)
    (bounded : x ≤ 3*n) : 2 ≤ n := by omega

/-- Bezout coefficients for the reduced magnitude ratio p/q force q to
divide D's total charge in thirds. -/
theorem denominator_standard {p q u v b d : ℤ}
    (reduced : u*p+v*q=1) (ratio : q*b=p*d) : q ∣ d := by
  refine ⟨u*b+v*d, ?_⟩
  calc
    d = (u*p+v*q)*d := by rw [reduced, one_mul]
    _ = u*(p*d) + q*(v*d) := by ring
    _ = q*(u*b+v*d) := by rw [← ratio]; ring

theorem half_standard {b d x n : ℤ}
    (hd : 0 < d) (half : d=2*b) (ratio : x=3*d)
    (bounded : x ≤ 3*n) : 6 ≤ x ∧ 2 ≤ n := by omega

end OPH.CatchCharge
