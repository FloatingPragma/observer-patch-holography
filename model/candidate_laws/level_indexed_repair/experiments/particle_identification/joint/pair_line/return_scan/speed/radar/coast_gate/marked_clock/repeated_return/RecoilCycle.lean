import Mathlib.Tactic

/-! Set c = 1. All physical quantities refer to a single inertial frame.
The work assay and a radiation-energy meter need independent calibration. -/
namespace OPH.OpticalRecoilCycle

/-- At rest initially, one free target of fixed positive mass cannot acquire
the same nonzero four-momentum increment in two successive cycles. -/
theorem two_mass_shells {M d z transverseSq : ℝ} (mass : 0 < M) (transverse : 0 ≤ transverseSq)
    (first : (M + d)^2 = M^2 + z^2 + transverseSq)
    (second : (M + 2*d)^2 = M^2 + (2*z)^2 + 4*transverseSq) :
    d = 0 ∧ z = 0 ∧ transverseSq = 0 := by
  have prod : M * d = 0 := by linear_combination first - second / 4
  have hd := (mul_eq_zero.mp prod).resolve_left (ne_of_gt mass)
  subst d
  have sum : z^2 + transverseSq = 0 := by linarith only [first]
  exact ⟨rfl, by nlinarith only [sum, transverse, sq_nonneg z],
    by linarith only [sum, transverse, sq_nonneg z]⟩

/-- With collinear massless inputs, positive-energy backward light alone
forces a negative energy-minus-forward-momentum change in an isolated target.
The other exit products can have arbitrary future-causal four-momenta. -/
theorem repeated_spectrum_needs_support {M d z transverseSq back sideMinus guideMinus : ℝ}
    (mass : 0 < M) (transverse : 0 ≤ transverseSq) (causal : 0 ≤ sideMinus)
    (first : (M + d)^2 = M^2 + z^2 + transverseSq)
    (second : (M + 2*d)^2 = M^2 + (2*z)^2 + 4*transverseSq)
    (balance : d - z = guideMinus - 2*back - sideMinus) :
    2*back ≤ guideMinus := by
  obtain ⟨hd, hz, _⟩ := two_mass_shells mass transverse first second
  linarith only [balance, hd, hz, causal]

/-- A finite energy bound without any repeatability of the recoil, any
individual incident energies, or any assigned outgoing side directions.
h is an independent lower bound on each of n returned photon energies. -/
theorem cumulative_budget {n : ℕ} {h back sideMinus M guideMinus remainingMinus : ℝ}
    (returns : (n : ℝ)*h ≤ back) (side : 0 ≤ sideMinus) (survives : 0 < remainingMinus)
    (conserved : M + guideMinus = 2*back + sideMinus + remainingMinus) :
    2*(n : ℝ)*h < M + guideMinus := by linarith

/-- In the common rest frame of the incident massive projectiles, a
strictly backward output has energy greater than gamma times its rest energy. -/
theorem backward_in_beam_frame {m E beta gamma z : ℝ} (lower : m ≤ E)
    (beam : 0 < beta) (boost : 0 < gamma) (backward : z < 0) :
    gamma*m < gamma*(E-beta*z) := by
  apply mul_lt_mul_of_pos_left _ boost
  linarith only [lower, mul_neg_of_pos_of_neg beam backward]

/-- Three incident and three outgoing projectiles of one mass in each
cycle, one leaving strictly backward. The other two have energy at least m
in the beam frame. The initially lab-rest target has at most (gamma-1)M
of kinetic energy available in that frame. W is outside energy in that frame. -/
theorem massive_ratio_budget {n : ℕ} {m M gamma W back side targetEnd : ℝ}
    (boost : 1 < gamma) (reversed : (n : ℝ)*(gamma*m) < back)
    (others : 2*(n : ℝ)*m ≤ side) (remnant : M ≤ targetEnd)
    (balance : gamma*M + 3*(n : ℝ)*m + W = targetEnd + back + side) :
    (n : ℝ)*m < M + W/(gamma-1) := by
  rw [← sub_lt_iff_lt_add', lt_div_iff₀ (sub_pos.mpr boost)]
  nlinarith only [reversed, others, remnant, balance]

/-- The relevant count is the total number of strictly backward products.
The other products can have any direction. Counts and balance refer to the
same incident species, common incident beam velocity and surviving target. -/
theorem counted_backward_budget {total reversed : ℕ} {m M gamma W back others targetEnd : ℝ}
    (boost : 1 < gamma) (rays : (reversed : ℝ)*(gamma*m) < back)
    (rest : ((total : ℝ) - reversed)*m ≤ others) (remnant : M ≤ targetEnd)
    (balance : gamma*M + (total : ℝ)*m + W = targetEnd + back + others) :
    (reversed : ℝ)*m < M + W/(gamma-1) := by
  rw [← sub_lt_iff_lt_add', lt_div_iff₀ (sub_pos.mpr boost)]
  nlinarith only [rays, rest, remnant, balance]

/-- A fixed positive projectile-to-target mass ratio cannot survive this
comparison for every finite cycle count with a passive isolated target. -/
theorem all_counts {m M : ℝ} (nonnegative : 0 ≤ m)
    (budgets : ∀ n : ℕ, 0 < n → (n : ℝ)*m < M) : m = 0 := by
  by_contra positive
  have hm : 0 < m := lt_of_le_of_ne nonnegative (Ne.symm positive)
  obtain ⟨n, hn⟩ := exists_nat_gt (max (M/m) 0)
  have hn' : M/m < (n : ℝ) := lt_of_le_of_lt (le_max_left _ _) hn
  have hn0 : (0 : ℝ) < (n : ℝ) := lt_of_le_of_lt (le_max_right _ _) hn
  have hnNat : 0 < n := by exact_mod_cast hn0
  linarith only [(div_lt_iff₀ hm).1 hn', budgets n hnNat]

/-- For a single free elastic reversal, equal incoming and outgoing speed
already identifies zero projectile rest energy. The projectile returns on
the same mass shell and the finite target starts at rest. No return energy
fraction has to be measured. Normalise both energies by the incident energy.
p,q are the positive incident and returned momentum magnitudes. -/
theorem equal_speed_elastic_reversal {f b p q M : ℝ} (pin : 0 < p) (pout : 0 < q)
    (positiveEnergy : 0 < f) (target : 0 < M) (remnant : 0 ≤ M + 1 - f)
    (inShell : p^2 = 1-b) (outShell : q^2 = f^2-b)
    (freeRecoil : (M+1-f)^2 = M^2+(p+q)^2) (sameSpeed : q = f*p) :
    f < 1 ∧ b = 0 := by
  have kick : 0 < (p+q)^2 := sq_pos_of_pos (add_pos pin pout)
  have less : f < 1 := by
    by_contra! h
    have bound : M+1-f ≤ M := by linarith only [h]
    have squared := mul_nonneg (sub_nonneg.mpr bound) (add_nonneg target.le remnant)
    nlinarith only [squared, freeRecoil, kick]
  have gap : 0 < 1-f^2 := by nlinarith only [mul_pos (sub_pos.mpr less) (add_pos zero_lt_one positiveEnergy)]
  have square := congrArg (fun x : ℝ => x^2) sameSpeed
  dsimp only at square
  have product : b*(1-f^2) = 0 := by linear_combination -square + outShell - f^2 * inShell
  exact ⟨less, (mul_eq_zero.mp product).resolve_right (ne_of_gt gap)⟩

end OPH.OpticalRecoilCycle
