import Geometry.MassShellKinematics

/-! A decay with at most one unobserved outgoing product. The charge and
four-momentum balances, exclusivity and mass-shell identification are
physical premises. Inputs are expressed in one observer's units with c = 1. -/
namespace OPH.MissingDaughter

open OPH.C2Soldering OPH.C1Lorentz

structure Product where
  momentum : Herm2
  charge : ℝ
  mass : ℝ
  nonneg : 0 ≤ mass
  shell : lorentzQ momentum = mass ^ 2

def missingMomentum : Option Product → Herm2
  | none => 0
  | some d => d.momentum

def missingCharge : Option Product → ℝ
  | none => 0
  | some d => d.charge

/-- The residual four-vector and charge refer to the same unidentified
product. Positive missing energy also rules out no missing product. -/
theorem exclusive {x : Option Product} {R : Herm2} {δ L : ℝ}
    (momentum : missingMomentum x = R) (charge : missingCharge x = δ)
    (energy : 0 < R.1) (neutral : δ = 0) (standard : 0 < L)
    (light : lorentzQ R < L ^ 2) :
    ∃ d, x = some d ∧ 0 < d.momentum.1 ∧ d.charge = 0 ∧
      d.mass ^ 2 = lorentzQ R ∧ d.mass < L := by
  cases x with
  | none =>
    simp [missingMomentum] at momentum
    subst R
    exact (lt_irrefl 0 energy).elim
  | some d =>
    change d.momentum = R at momentum
    change d.charge = δ at charge
    subst R
    refine ⟨d, rfl, energy, charge.trans neutral, d.shell.symm, ?_⟩
    rw [d.shell] at light
    nlinarith [d.nonneg]

/-- A charge interval strictly inside an independently established gap
certifies exact neutrality. Without the gap it gives only a bound. -/
theorem charge_from_gap {q g : ℝ} (spectrum : q = 0 ∨ g ≤ |q|)
    (reading : |q| < g) : q = 0 :=
  spectrum.resolve_right (not_le.mpr reading)

/-- Bounds on missing energy and squared spatial momentum give an
invariant interval. Correlated inputs may use a joint enclosure instead. -/
theorem invariant_interval (R : Herm2) {a b l u : ℝ}
    (a0 : 0 ≤ a) (aE : a ≤ R.1) (Eb : R.1 ≤ b)
    (pl : l ≤ spatialNormSq R.2) (pu : spatialNormSq R.2 ≤ u) :
    a ^ 2 - u ≤ lorentzQ R ∧ lorentzQ R ≤ b ^ 2 - l := by
  unfold lorentzQ
  constructor
  · nlinarith [sq_le_sq' (by linarith : -R.1 ≤ a) aE]
  · nlinarith [sq_le_sq' (by linarith : -b ≤ R.1) Eb]

/-- Collinear photons with energies four and one have the same total
four-momentum as a single massive neutral product. -/
theorem two_photon_control :
    let a : Herm2 := (4, ![4, 0, 0])
    let b : Herm2 := (1, ![-1, 0, 0])
    lorentzQ a = 0 ∧ lorentzQ b = 0 ∧ lorentzQ (a + b) = 16 := by
  norm_num [lorentzQ, spatialNormSq, Fin.sum_univ_succ]

#print axioms exclusive
#print axioms charge_from_gap
#print axioms invariant_interval
#print axioms two_photon_control

end OPH.MissingDaughter
