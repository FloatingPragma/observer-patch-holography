import ObserverPatchHolography.EinsteinBranch.LoadedEndpoint

namespace OPH.EinsteinBranch.ExteriorMaterialField

open LoadedEndpoint (ordinary written writeResponse)
open TaggedClockCurrent (contact)

/-- The blank and written physical contacts are unchanged by paired load reversal. -/
theorem conjugate_contacts (k : ℝ) (a b : ℕ) (ha : a ≤ 2) (hb : b ≤ 2) :
    contact k (2-a) (2-b) = contact k a b ∧ written k (2-a) (2-b) = written k a b := by
  interval_cases a <;> interval_cases b <;> norm_num [contact,written]

/-- At a blank reference the port with load two and the port with load zero
have a formation-energy difference of four times the ordinary contrast price. -/
theorem private_formation_difference (k : ℝ) :
    k*((2:ℝ)^2-1) - k*((0:ℝ)^2-1) = 4*k := by ring

/-- The measured change in insertion energy at a receiver. Only the endpoint
that shares both a write and a delivery contributes to the joint difference. -/
theorem insertion_map (k d : ℝ) (q : ℕ) (hq : q=0 ∨ q=2) (touch joint : Bool) :
    (if joint then -d*((writeResponse k q 0+writeResponse k q 2)/2-writeResponse k q 1) else 0) =
        (if joint then -d*(4*k-1/4) else 0) ∧
    (if touch then -(ordinary k q 0+ordinary k q 2)/2 else 0) =
        (if touch then -(3/4:ℝ) else 0) := by
  have H := LoadedEndpoint.native_contact_differences k q hq
  have hwrite : (writeResponse k q 0+writeResponse k q 2)/2-writeResponse k q 1 =
      4*k-1/4 := by rw [H.1,H.2.1]; ring
  have hstock : -(ordinary k q 0+ordinary k q 2)/2 = -(3/4:ℝ) := by linarith [H.2.2]
  rw [hwrite,hstock]
  exact ⟨rfl,rfl⟩

theorem exterior_flux {E V : Type*} (cut : Finset E) (a b : E → V)
    (weight : E → ℝ) (potential : V → ℝ) (flat : ∀ e ∈ cut, potential (a e) = potential (b e)) :
    ∑ e ∈ cut, weight e*(potential (b e)-potential (a e)) = 0 :=
  Finset.sum_eq_zero fun e he => by rw [flat e he]; ring

theorem zero_flux_excludes_positive_mass (g m : ℝ) (hg : 0 < g) (hm : 0 < m) :
    (0:ℝ) ≠ g*m := ne_of_lt (mul_pos hg hm)

def terminal {V : Type*} (p : V) (steps : List V) : V :=
  match steps with
  | [] => p
  | q :: rest => terminal q rest

def netCrossings {V : Type*} (inside : V → ℤ) (p : V) (steps : List V) : ℤ :=
  match steps with
  | [] => 0
  | q :: rest => inside p - inside q + netCrossings inside q rest

/-- Every actual itinerary counts holds and recrossings with the recorded signs. -/
theorem signed_path_balance {V : Type*} (inside : V → ℤ) (p : V) (steps : List V) :
    netCrossings inside p steps = inside p - inside (terminal p steps) := by
  induction steps generalizing p with
  | nil => simp [netCrossings,terminal]
  | cons q rest ih => simp only [netCrossings,terminal,ih]; ring

/-- Superposition of arbitrarily many wholly enclosed reroutings, at any weights. -/
theorem enclosed_population {ι : Type*} (s : Finset ι) (w emit exitA exitB : ι → ℝ)
    (a : ∀ i ∈ s, exitA i = emit i) (b : ∀ i ∈ s, exitB i = emit i) :
    ∑ i ∈ s, w i*(exitA i-exitB i) = 0 :=
  Finset.sum_eq_zero fun i hi => by rw [a i hi,b i hi]; ring

section Green
variable {V : Type*} [AddCommGroup V] [Module ℝ V]

/-- Closing a single unit-conductance bond changes the grounded source
equation by the endpoint contrast times the signed pair of ordinary sources. -/
theorem ordinary_green_response (L : V →ₗ[ℝ] V) (drop : V →ₗ[ℝ] ℝ)
    (hL : Function.Injective L) (source bond u v closed : V)
    (hu : L u = source) (hv : L v = bond) (hc : L closed = source + drop closed • bond) :
    closed = u + drop closed • v := by
  apply hL
  simp [hu,hv,hc]

/-- An independently calibrated difference of ordinary Green columns fixes
the strength of the entire response, including exterior detector addresses. -/
theorem ordinary_green_strength (drop : V →ₗ[ℝ] ℝ) (u v closed : V)
    (h : closed = u + drop closed • v) (hd : 1-drop v ≠ 0) :
    drop closed = drop u/(1-drop v) := by
  have h' := congrArg (fun y => drop y) h
  simp only [map_add,map_smul,smul_eq_mul] at h'
  apply (eq_div_iff hd).2
  linarith

theorem terminal_forecast (f : V →ₗ[ℝ] ℝ) (u v closed : V) (d c : ℝ)
    (h : closed = u + c • v) : d*(f closed-f u) = d*c*(f v) := by
  rw [h,map_add,map_smul,smul_eq_mul]
  ring
end Green

assert_no_sorry conjugate_contacts
assert_no_sorry private_formation_difference
assert_no_sorry insertion_map
assert_no_sorry exterior_flux
assert_no_sorry zero_flux_excludes_positive_mass
assert_no_sorry signed_path_balance
assert_no_sorry enclosed_population
assert_no_sorry ordinary_green_response
assert_no_sorry ordinary_green_strength
assert_no_sorry terminal_forecast

#print axioms conjugate_contacts
#print axioms private_formation_difference
#print axioms insertion_map
#print axioms exterior_flux
#print axioms zero_flux_excludes_positive_mass
#print axioms signed_path_balance
#print axioms enclosed_population
#print axioms ordinary_green_response
#print axioms ordinary_green_strength
#print axioms terminal_forecast

end OPH.EinsteinBranch.ExteriorMaterialField
