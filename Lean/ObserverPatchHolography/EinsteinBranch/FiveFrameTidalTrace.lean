import ObserverPatchHolography.EinsteinBranch.QuantitativeSmallBall
import Mathlib.Util.AssertNoSorry

/-!
# Five frame balances give the trace of the tide at one event

**What is read.** Five observers pass through one event with the unit future velocities
`frames`: one at rest and four at the speed `√3/2` along four body diagonals of a cube. On its
small ball of proper radius `ℓ` each of them reads a change of entropy `s i` and a change of
boundary area at fixed volume `a i`.

**What is assumed.** For each observer three bounds hold with errors `eb i`, `ea i`, `es i`: the
first law `|s - 2π C_ℓ T(u,u)| ≤ eb`, the area response `|a + C_ℓ (G(u,u) - Λ)| ≤ ea` and
stationarity `|s + η a| ≤ es`, with one gain `η > 0` and `C_ℓ = 4π ℓ⁴/15`. The trace of the tidal
matrix of free test bodies at the centre is `traceK = -(G₀₀ + G₁₁ + G₂₂ + G₃₃)/2`. This is the
identity `tr K = -Ric(u,u)` of geodesic deviation for a Lorentzian metric, and it enters as the
supplied hypothesis `htrace`.

**What follows.** The five charges of a symmetric form combine to the sum of its diagonal
(`decode`), Einstein's tensor fixes `Ric₀₀` (`ricci_from_einstein`), and the trace of the tide is
`Λ - (2π/η)(T₀₀ + T₁₁ + T₂₂ + T₃₃)/2` within `(3 E₀ + (E₁ + E₂ + E₃ + E₄)/4)/2`, where
`E i = (eb i + η ea i + es i)/(η C_ℓ)` (`five_balance`).
-/

namespace OPH.EinsteinBranch.FiveFrameTidalTrace

open OPH.EinsteinBranch.Quantitative

noncomputable section

/-- Five unit future velocities at one event: rest, and four boosts at the speed `√3/2`. -/
def frames : Fin 5 → V 3 :=
  ![![1,0,0,0], ![2,1,1,1], ![2,1,-1,-1], ![2,-1,1,-1], ![2,-1,-1,1]]

/-- The value of the symmetric form `B` on the velocity of observer `r`. -/
def charge (B : Mat 3) (r : Fin 5) := quadOf B (frames r)

/-- The sum of the four diagonal components of `B` in the rest frame. -/
def diagonalSum (B : Mat 3) := B 0 0 + B 1 1 + B 2 2 + B 3 3

/-- The combination of five frame readings that returns the diagonal sum. -/
def combine (q : Fin 5 → ℝ) :=
  (q 1 + q 2 + q 3 + q 4)/4 - 3*q 0

/-- Each of the five velocities is unit, timelike and future directed. -/
theorem future_unit (r : Fin 5) : quadOf (eta 3) (frames r) = -1 ∧ 0 < frames r 0 := by
  fin_cases r <;> norm_num [frames, quadOf, bilinOf, eta, Fin.sum_univ_succ]

/-- The five frame charges of any form `B` combine to the sum of its diagonal components. -/
theorem decode (B : Mat 3) : combine (charge B) = diagonalSum B := by
  simp [combine, charge, frames, quadOf, bilinOf, diagonalSum, Fin.sum_univ_succ]
  ring

/-- If the diagonal of `G` is that of an Einstein tensor built from `R` in 3+1 dimensions, then
`R 0 0` is half the combined five frame charges of `G`. -/
theorem ricci_from_einstein (G R : Mat 3)
    (h : ∀ i, G i i = R i i -
      (eta 3 i i) * (-R 0 0 + R 1 1 + R 2 2 + R 3 3)/2) :
    R 0 0 = combine (charge G)/2 := by
  rw [decode]
  simp [diagonalSum, h, eta]
  ring

/-- Five observers with bounded errors in first law, area response and stationarity fix the
trace of the tide: `|traceK - (Λ - (2π/η) (diagonal sum of T)/2)|` is at most
`(3 E 0 + (E 1 + E 2 + E 3 + E 4)/4)/2`. The identity `traceK = -(diagonal sum of G)/2` is a
hypothesis. -/
theorem five_balance (G T : Mat 3) (Λ η ℓ traceK : ℝ) (s a eb ea es : Fin 5 → ℝ)
    (hη : 0 < η) (hℓ : 0 < ℓ)
    (hb : ∀ i, |s i - 2*Real.pi*coefficient ℓ*charge T i| ≤ eb i)
    (ha : ∀ i, |a i + coefficient ℓ*(charge G i-Λ)| ≤ ea i)
    (hs : ∀ i, |s i + η*a i| ≤ es i)
    (htrace : traceK = -diagonalSum G/2) :
    let E := fun i => (eb i + η*ea i + es i)/(η*coefficient ℓ)
    |traceK - (Λ - (2*Real.pi/η)*diagonalSum T/2)| ≤
      (3*E 0 + (E 1 + E 2 + E 3 + E 4)/4)/2 := by
  dsimp only
  let err := fun i => charge G i - Λ - (2*Real.pi/η)*charge T i
  have per (i : Fin 5) : |err i| ≤ (eb i+η*ea i+es i)/(η*coefficient ℓ) :=
    residual_bound (s i) (a i) (charge G i) (charge T i) Λ η ℓ (eb i) (ea i) (es i)
      hη hℓ (hb i) (ha i) (hs i)
  have ident : traceK - (Λ - (2*Real.pi/η)*diagonalSum T/2) = -(combine err)/2 := by
    rw [htrace, ← decode G, ← decode T]
    dsimp [combine, err]
    ring
  rw [ident]
  unfold combine
  have h0 := abs_le.mp (per 0)
  have h1 := abs_le.mp (per 1)
  have h2 := abs_le.mp (per 2)
  have h3 := abs_le.mp (per 3)
  have h4 := abs_le.mp (per 4)
  apply abs_le.mpr
  constructor <;> linarith

end

assert_no_sorry future_unit
assert_no_sorry decode
assert_no_sorry ricci_from_einstein
assert_no_sorry five_balance

#print axioms future_unit
#print axioms decode
#print axioms ricci_from_einstein
#print axioms five_balance

end OPH.EinsteinBranch.FiveFrameTidalTrace
