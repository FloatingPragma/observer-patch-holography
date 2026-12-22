import Mathlib

namespace OPH.MamenasVisser.PacketCharge

/-- Compressing a conserved additive total charge onto the measured charged
    donor and daughter tags gives this intertwiner. The actual accepted
    branch sends the reference vacuum to the single identified packet. A
    sharp output charge follows even for a non-diagonal reservoir meter. -/
theorem closed_branch_charge {V : Type*} [AddCommGroup V] [Module ℂ V]
    (Q F : V →ₗ[ℂ] V) (vac : V) (qvac qp qd : ℂ)
    (zero : Q vac = qvac • vac)
    (closedBranch : ∀ x, Q (F x) = F (Q x) + (qp-qd) • F x) :
    Q (F vac) = (qvac + (qp-qd)) • F vac := by
  rw [closedBranch, zero, map_smul, add_smul]

/-- The extension from transferred charge to whole-packet charge needs the
    current carried by the rest of the closed apparatus. -/
theorem packet_and_support {initial final packet support : ℝ}
    (conserves : initial = final + packet + support) :
    packet = (initial-final)-support := by linarith

/-- A causal positive-energy packet admits a rest-mass cap in the same
    energy chart, including a packet with internal structure. -/
theorem causal_mass_cap {energy mass p2 upper : ℝ}
    (he : 0 ≤ energy) (hm : 0 ≤ mass) (hp : 0 ≤ p2)
    (shell : mass^2 = energy^2 - p2) (measured : energy ≤ upper) :
    mass ≤ upper := by
  apply le_trans _ measured
  by_contra! h
  have strict := (sq_lt_sq₀ he hm).mpr h
  linarith

/-- Equal-energy opposite recoil momenta allow a light packet and a closed
    momentum ledger without any change of the support's energy. -/
theorem equal_energy_recoil (energy mass : ℝ) :
    mass^2 + (energy/2)^2 = mass^2 + (-energy/2)^2 ∧
    energy/2 = energy + (-energy/2) := by constructor <;> ring

end OPH.MamenasVisser.PacketCharge
