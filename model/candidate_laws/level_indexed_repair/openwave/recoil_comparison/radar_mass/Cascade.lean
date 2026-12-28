import Mathlib

/-! Two rest targets of the same mass. All light-cone momenta are in units of
that mass. The incident science projectile may be timelike. The radar probes
that measure target rapidity are a separate, calibrated instrument. -/

namespace OPH.RadarCascade

/-- An unchanged projectile mass shell and both conserved longitudinal
components select the nontrivial scattering branch. a and b are the outgoing
projectile components in the original orientation. -/
theorem branch {u v D a b : ℝ} (hD : 0 < D) (moves : D ≠ 1)
    (plus : a + D = u + 1) (minus : b + 1 / D = v + 1) (shell : a*b = u*v) :
    D*(1+v) = 1+u := by
  have ha : a = u+1-D := by linarith
  have hb : b = v+1-1/D := by linarith
  rw [ha, hb] at shell
  field_simp at shell
  have product : (D-1)*(D*(1+v)-(1+u)) = 0 := by
    linear_combination -shell
  exact sub_eq_zero.mp ((mul_eq_zero.mp product).resolve_left (sub_ne_zero.mpr moves))

/-- Turn around the coordinate axis for the next target. Outgoing lab minus
becomes the new incident plus. -/
theorem reversed_components {u v D a b : ℝ} (hD : 0 < D)
    (law : D*(1+v) = 1+u) (plus : a + D = u + 1) (minus : b + 1/D = v+1) :
    b = u / D ∧ a = D*v := by
  constructor
  · apply (eq_div_iff hD.ne').mpr
    field_simp at minus
    nlinarith [law]
  · nlinarith [law]

/-- The reverse-axis forward component exceeds the backward one exactly for a
lighter projectile, once a nonzero forward incidence is given. -/
theorem reversal_criterion {u v D : ℝ} (forward : v < u) (hv : 0 ≤ v) (hD : 0 < D)
    (law : D*(1+v) = 1+u) : D*v < u/D ↔ u*v < 1 := by
  rw [lt_div_iff₀ hD]
  have hid : (u - D*v*D)*(1+v)^2 = (u-v)*(1-u*v) := by
    linear_combination -v * (D*(1+v)+(1+u)) * law
  have hpos : 0 < (1+v)^2 := sq_pos_of_pos (by linarith)
  constructor
  · intro h
    have h1 : 0 < (u-v)*(1-u*v) := hid ▸ mul_pos (sub_pos.mpr h) hpos
    exact sub_pos.mp (pos_of_mul_pos_right h1 (sub_pos.mpr forward).le)
  · intro h
    have h1 : 0 < (u-D*v*D)*(1+v)^2 := hid.symm ▸ mul_pos (sub_pos.mpr forward) (sub_pos.mpr h)
    exact sub_pos.mp (pos_of_mul_pos_left h1 hpos.le)

/-- The second target is initially at rest and receives the reversed components
of the first output without an intervening change. -/
theorem deficit {u v D S : ℝ} (hD : D ≠ 0)
    (first : D*(1+v) = 1+u) (second : S*(1+D*v) = 1+u/D) :
    (2-1/D)-S = v*(D*S-1) := by
  field_simp at second ⊢
  nlinarith [second]

theorem invert {u v D S : ℝ} (hD : D ≠ 0) (positive : 1 < D*S)
    (first : D*(1+v) = 1+u) (second : S*(1+D*v) = 1+u/D) :
    v = ((2-1/D)-S)/(D*S-1) ∧ u = D*(1+v)-1 := by
  constructor
  · exact (eq_div_iff (sub_pos.mpr positive).ne').mpr (deficit hD first second).symm
  · linarith

/-- Ideal equality, at nonzero recoil, decides the projectile's invariant mass
on the admitted elastic domain. -/
theorem massless_iff {u v D S : ℝ} (hu : u ≠ 0) (hD : D ≠ 0) (positive : 1 < D*S)
    (first : D*(1+v) = 1+u) (second : S*(1+D*v) = 1+u/D) :
    S = 2-1/D ↔ u*v = 0 := by
  have key := deficit hD first second
  constructor
  · intro h
    rw [h, sub_self] at key
    have hv := (mul_eq_zero.mp key.symm).resolve_right (by rw [← h]; exact (sub_pos.mpr positive).ne')
    rw [hv, mul_zero]
  · intro h
    rw [(mul_eq_zero.mp h).resolve_left hu, zero_mul] at key
    linarith

/-- An upper allowance on the measured deficit and a strictly positive lower
bound on the denominator bound the backward component, even if zero is allowed. -/
theorem component_bound {v D S gap den : ℝ} (hv : 0 ≤ v) (hd : 0 < den)
    (den_low : den ≤ D*S-1) (gap_hi : (2-1/D)-S ≤ gap)
    (identity : (2-1/D)-S = v*(D*S-1)) : v ≤ gap/den := by
  apply (le_div_iff₀ hd).mpr
  exact (mul_le_mul_of_nonneg_left den_low hv).trans (identity ▸ gap_hi)

/-- A mixture of enrolled energies needs no incident line when both recoils are
paired per event. An exactly vanishing mean of nonnegative residuals leaves
no positive-weight member with a positive residual. -/
theorem paired_zero {ι : Type*} [Fintype ι] (w z : ι → ℝ)
    (hw : ∀ i, 0 < w i) (hz : ∀ i, 0 ≤ z i) (avg : ∑ i, w i * z i = 0) :
    ∀ i, z i = 0 := by
  intro i
  have bound : w i * z i ≤ ∑ j, w j * z j :=
    Finset.single_le_sum (fun j _ => mul_nonneg (hw j).le (hz j)) (Finset.mem_univ i)
  rw [avg] at bound
  exact le_antisymm (nonpos_of_mul_nonpos_right bound (hw i)) (hz i)

end OPH.RadarCascade
