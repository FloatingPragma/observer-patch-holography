-- Check from the RER root:
--   (cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/SeamGain.lean)
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.CharZero.Defs
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

set_option autoImplicit false

open scoped BigOperators

namespace ReciprocalSeam.SeamGain

/-!
# The seam gain is forced by the owners' Gauss comparison

Owners `V` form a finite graph. `E x y` is the outward seam reading of owner `x` on its
seam to `y` (zero where no seam is enrolled), `ρ x` the owner's calibrated charge reading.
A local write on the seam `(a, b)` changes the endpoint charges by `+q` at `a` and `-q` at
`b` and shifts the oriented seam reading by `g * q` (gain `g`). The specification of the
Reciprocal Seam law sets `E'(a,b) = E(a,b) + Q(a)' - Q(a)`, that is `g = 1`.

What the observers compare:
* each owner compares its outward sum with its own charge reading (`gauss`);
* an observer on a closed cut sums the outward readings of the seams leaving a region
  (`cut`) and compares the sum with the charge readings inside (`enclosed`).

Results:
* `gauss_write`: the write changes owner `x`'s Gauss reading by `(g-1) q ([x=a]-[x=b])`.
* `endpoints_preserved_iff`: the Gauss readings at both endpoints are unchanged for
  every `q` exactly when `g = 1`.
* `cut_minus_enclosed_write`: on every region, cut minus enclosed changes by
  `(g-1) q ([a∈S]-[b∈S])`; no antisymmetry or calibration is used.
* `one_endpoint_cut`: after a write on a calibrated preparation, a closed cut around one
  endpoint reads the enclosed charge plus `(g-1) q`.
* `gauss_cut` (char 0): Gauss at every owner of `S` and antisymmetric readings give
  cut = enclosed, because every interior seam cancels.
* `cuts_agree_iff`: starting from Gauss at every owner, every closed cut reads its
  enclosed charge after every write exactly when `g = 1`.
-/

section Ring

variable {V R : Type*} [Fintype V] [DecidableEq V] [CommRing R]

/-- Outward divergence at an owner: the sum of its outward seam readings. -/
def div (E : V → V → R) (x : V) : R := ∑ y, E x y

/-- The owner's Gauss reading: outward divergence minus its own charge reading. -/
def gauss (E : V → V → R) (ρ : V → R) (x : V) : R := div E x - ρ x

/-- Seam readings after a write on `(a, b)` with gain `g` and transferred charge `q`. -/
def writeFlux (E : V → V → R) (a b : V) (g q : R) : V → V → R :=
  fun x y => E x y + g * q * ((if x = a ∧ y = b then 1 else 0) - (if x = b ∧ y = a then 1 else 0))

/-- Charge readings after the same write: `+q` at `a`, `-q` at `b`. -/
def writeCharge (ρ : V → R) (a b : V) (q : R) : V → R :=
  fun x => ρ x + q * ((if x = a then 1 else 0) - (if x = b then 1 else 0))

/-- Readings across the closed cut of region `S`, each oriented outward. -/
def cut (E : V → V → R) (S : Finset V) : R := ∑ x ∈ S, ∑ y ∈ Sᶜ, E x y

/-- Charge readings inside the region. -/
def enclosed (ρ : V → R) (S : Finset V) : R := ∑ x ∈ S, ρ x

omit [Fintype V] in
/-- The write keeps the readings reciprocal: the far end reads the opposite value. -/
theorem writeFlux_antisymm (E : V → V → R) (a b : V) (g q : R)
    (hE : ∀ x y, E x y = -E y x) (x y : V) :
    writeFlux E a b g q x y = -writeFlux E a b g q y x := by
  unfold writeFlux
  rw [hE x y]
  have e1 : (y = a ∧ x = b) ↔ (x = b ∧ y = a) := and_comm
  have e2 : (y = b ∧ x = a) ↔ (x = a ∧ y = b) := and_comm
  simp only [e1, e2]
  ring

theorem div_write (E : V → V → R) {a b : V} (_hab : a ≠ b) (g q : R) (x : V) :
    div (writeFlux E a b g q) x =
      div E x + g * q * ((if x = a then 1 else 0) - (if x = b then 1 else 0)) := by
  unfold div writeFlux
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_sub_distrib]
  have h1 : (∑ y : V, (if x = a ∧ y = b then (1 : R) else 0)) = if x = a then 1 else 0 := by
    by_cases hx : x = a <;> simp [hx]
  have h2 : (∑ y : V, (if x = b ∧ y = a then (1 : R) else 0)) = if x = b then 1 else 0 := by
    by_cases hx : x = b <;> simp [hx]
  rw [h1, h2]

/-- The write changes the Gauss reading of owner `x` by `(g - 1) q ([x = a] - [x = b])`. -/
theorem gauss_write (E : V → V → R) (ρ : V → R) {a b : V} (hab : a ≠ b) (g q : R) (x : V) :
    gauss (writeFlux E a b g q) (writeCharge ρ a b q) x =
      gauss E ρ x + (g - 1) * q * ((if x = a then 1 else 0) - (if x = b then 1 else 0)) := by
  unfold gauss
  rw [div_write E hab g q x]
  unfold writeCharge
  ring

/-- Every owner other than the two endpoints keeps its Gauss reading, for every gain. -/
theorem gauss_write_off (E : V → V → R) (ρ : V → R) {a b : V} (hab : a ≠ b) (g q : R)
    {x : V} (hxa : x ≠ a) (hxb : x ≠ b) :
    gauss (writeFlux E a b g q) (writeCharge ρ a b q) x = gauss E ρ x := by
  rw [gauss_write E ρ hab g q x]
  simp [hxa, hxb]

theorem gauss_write_left (E : V → V → R) (ρ : V → R) {a b : V} (hab : a ≠ b) (g q : R) :
    gauss (writeFlux E a b g q) (writeCharge ρ a b q) a = gauss E ρ a + (g - 1) * q := by
  rw [gauss_write E ρ hab g q a]
  simp [hab]

theorem gauss_write_right (E : V → V → R) (ρ : V → R) {a b : V} (hab : a ≠ b) (g q : R) :
    gauss (writeFlux E a b g q) (writeCharge ρ a b q) b = gauss E ρ b - (g - 1) * q := by
  rw [gauss_write E ρ hab g q b]
  simp [Ne.symm hab]
  ring

/-- **Gain forced at the endpoints.** Both endpoint Gauss readings survive the write for
every transferred charge exactly when the gain is one. -/
theorem endpoints_preserved_iff (E : V → V → R) (ρ : V → R) {a b : V} (hab : a ≠ b) (g : R) :
    (∀ q : R, gauss (writeFlux E a b g q) (writeCharge ρ a b q) a = gauss E ρ a ∧
        gauss (writeFlux E a b g q) (writeCharge ρ a b q) b = gauss E ρ b) ↔ g = 1 := by
  constructor
  · intro h
    have h1 := (h 1).1
    rw [gauss_write_left E ρ hab g 1] at h1
    linear_combination h1
  · rintro rfl q
    refine ⟨?_, ?_⟩
    · rw [gauss_write_left E ρ hab 1 q]; ring
    · rw [gauss_write_right E ρ hab 1 q]; ring

/-- Every owner keeps its Gauss reading under every write exactly when the gain is one. -/
theorem all_owners_preserved_iff (E : V → V → R) (ρ : V → R) {a b : V} (hab : a ≠ b) (g : R) :
    (∀ q : R, ∀ x : V, gauss (writeFlux E a b g q) (writeCharge ρ a b q) x = gauss E ρ x) ↔
      g = 1 := by
  constructor
  · intro h
    have h1 := h 1 a
    rw [gauss_write_left E ρ hab g 1] at h1
    linear_combination h1
  · rintro rfl q x
    rw [gauss_write E ρ hab 1 q x]; ring

theorem cut_write (E : V → V → R) {a b : V} (_hab : a ≠ b) (g q : R) (S : Finset V) :
    cut (writeFlux E a b g q) S =
      cut E S + g * q * ((if a ∈ S then 1 else 0) - (if b ∈ S then 1 else 0)) := by
  unfold cut writeFlux
  simp only [Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_sub_distrib]
  have pair : ∀ c d : V, (∑ x ∈ S, ∑ y ∈ Sᶜ, (if x = c ∧ y = d then (1 : R) else 0)) =
      if c ∈ S ∧ d ∉ S then 1 else 0 := by
    intro c d
    have inner : ∀ x, (∑ y ∈ Sᶜ, (if x = c ∧ y = d then (1 : R) else 0)) =
        if x = c then (if d ∈ Sᶜ then 1 else 0) else 0 := by
      intro x
      by_cases hx : x = c
      · simp only [hx, true_and, if_true]
        exact Finset.sum_ite_eq' Sᶜ d (fun _ => (1 : R))
      · simp [hx]
    rw [Finset.sum_congr rfl (fun x _ => inner x), Finset.sum_ite_eq']
    by_cases hc : c ∈ S <;> by_cases hd : d ∈ S <;> simp [hc, hd]
  have h1 := pair a b
  have h2 := pair b a
  rw [h1, h2]
  by_cases ha : a ∈ S <;> by_cases hb : b ∈ S <;> simp [ha, hb]

omit [Fintype V] in
theorem enclosed_write (ρ : V → R) {a b : V} (q : R) (S : Finset V) :
    enclosed (writeCharge ρ a b q) S =
      enclosed ρ S + q * ((if a ∈ S then 1 else 0) - (if b ∈ S then 1 else 0)) := by
  unfold enclosed writeCharge
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_sub_distrib,
    Finset.sum_ite_eq', Finset.sum_ite_eq']

/-- **Cut comparison under one write.** On every region, the cut reading minus the
enclosed charge changes by `(g - 1) q ([a ∈ S] - [b ∈ S])`. -/
theorem cut_minus_enclosed_write (E : V → V → R) (ρ : V → R) {a b : V} (hab : a ≠ b)
    (g q : R) (S : Finset V) :
    cut (writeFlux E a b g q) S - enclosed (writeCharge ρ a b q) S =
      (cut E S - enclosed ρ S) +
        (g - 1) * q * ((if a ∈ S then 1 else 0) - (if b ∈ S then 1 else 0)) := by
  rw [cut_write E hab g q S, enclosed_write ρ q S]
  ring

/-- **A closed cut around one endpoint.** On a preparation whose cut reads its enclosed
charge, after the write the cut reads the enclosed charge plus `(g - 1) q`. -/
theorem one_endpoint_cut (E : V → V → R) (ρ : V → R) {a b : V} (hab : a ≠ b) (g q : R)
    (S : Finset V) (ha : a ∈ S) (hb : b ∉ S) (calibrated : cut E S = enclosed ρ S) :
    cut (writeFlux E a b g q) S = enclosed (writeCharge ρ a b q) S + (g - 1) * q := by
  have h := cut_minus_enclosed_write E ρ hab g q S
  rw [calibrated] at h
  simp only [ha, hb, if_true, if_false] at h
  linear_combination h

/-- A cut around both endpoints reads the enclosed charge for every gain. -/
theorem both_endpoints_cut (E : V → V → R) (ρ : V → R) {a b : V} (hab : a ≠ b) (g q : R)
    (S : Finset V) (ha : a ∈ S) (hb : b ∈ S) (calibrated : cut E S = enclosed ρ S) :
    cut (writeFlux E a b g q) S = enclosed (writeCharge ρ a b q) S := by
  have h := cut_minus_enclosed_write E ρ hab g q S
  rw [calibrated] at h
  simp only [ha, hb, if_true] at h
  linear_combination h

end Ring

section CharZero

variable {V K : Type*} [Fintype V] [DecidableEq V] [Field K] [CharZero K]

/-- Interior seams cancel: with reciprocal readings, the outward sums of the owners in `S`
add up to the readings across the cut of `S`. -/
theorem sum_div_eq_cut (E : V → V → K) (hE : ∀ x y, E x y = -E y x) (S : Finset V) :
    ∑ x ∈ S, div E x = cut E S := by
  unfold div cut
  have split : ∀ x, (∑ y, E x y) = (∑ y ∈ S, E x y) + ∑ y ∈ Sᶜ, E x y := fun x =>
    (Finset.sum_add_sum_compl S (E x)).symm
  simp only [split, Finset.sum_add_distrib]
  have interior : (∑ x ∈ S, ∑ y ∈ S, E x y) = 0 := by
    set X := ∑ x ∈ S, ∑ y ∈ S, E x y with hX
    have hneg : X = -X := by
      calc X = ∑ y ∈ S, ∑ x ∈ S, E x y := Finset.sum_comm
        _ = ∑ y ∈ S, ∑ x ∈ S, -E y x := by simp only [← hE]
        _ = -X := by simp [hX, Finset.sum_neg_distrib]
    have h2 : ((1 + 1 : ℕ) : K) * X = 0 := by push_cast; linear_combination hneg
    have h2ne : ((1 + 1 : ℕ) : K) ≠ 0 := Nat.cast_ne_zero.mpr (by decide)
    rcases mul_eq_zero.mp h2 with h | h
    · exact absurd h h2ne
    · exact h
  rw [interior, zero_add]

/-- Gauss at every owner of `S` makes the cut read the enclosed charge. -/
theorem gauss_cut (E : V → V → K) (ρ : V → K) (hE : ∀ x y, E x y = -E y x) (S : Finset V)
    (hG : ∀ x ∈ S, gauss E ρ x = 0) : cut E S = enclosed ρ S := by
  rw [← sum_div_eq_cut E hE S]
  unfold enclosed
  refine Finset.sum_congr rfl fun x hx => ?_
  have := hG x hx
  unfold gauss at this
  linear_combination this

/-- **Every cut agrees with its enclosed charge after every write exactly at gain one.**
Start from reciprocal readings with Gauss at every owner. -/
theorem cuts_agree_iff (E : V → V → K) (ρ : V → K) (hE : ∀ x y, E x y = -E y x)
    (hG : ∀ x, gauss E ρ x = 0) {a b : V} (hab : a ≠ b) (g : K) :
    (∀ q : K, ∀ S : Finset V,
        cut (writeFlux E a b g q) S = enclosed (writeCharge ρ a b q) S) ↔ g = 1 := by
  have cal : ∀ S : Finset V, cut E S = enclosed ρ S := fun S =>
    gauss_cut E ρ hE S (fun x _ => hG x)
  constructor
  · intro h
    have h1 := h 1 {a}
    have hb : b ∉ ({a} : Finset V) := by simp [Ne.symm hab]
    rw [one_endpoint_cut E ρ hab g 1 {a} (Finset.mem_singleton_self a) hb (cal {a})] at h1
    linear_combination h1
  · rintro rfl q S
    have h := cut_minus_enclosed_write E ρ hab 1 q S
    rw [cal S, sub_self, zero_add, sub_self, zero_mul, zero_mul] at h
    linear_combination h

/-- Under gain `g`, a calibrated cut around the endpoint `a` alone reads the enclosed
charge plus `(g - 1) q`, and the same holds after the write for every gain. -/
theorem one_endpoint_from_gauss (E : V → V → K) (ρ : V → K) (hE : ∀ x y, E x y = -E y x)
    (hG : ∀ x, gauss E ρ x = 0) {a b : V} (hab : a ≠ b) (g q : K) (S : Finset V)
    (ha : a ∈ S) (hb : b ∉ S) :
    cut (writeFlux E a b g q) S - enclosed (writeCharge ρ a b q) S = (g - 1) * q := by
  rw [one_endpoint_cut E ρ hab g q S ha hb (gauss_cut E ρ hE S (fun x _ => hG x))]
  ring

end CharZero

end ReciprocalSeam.SeamGain

#print axioms ReciprocalSeam.SeamGain.writeFlux_antisymm
#print axioms ReciprocalSeam.SeamGain.gauss_write
#print axioms ReciprocalSeam.SeamGain.endpoints_preserved_iff
#print axioms ReciprocalSeam.SeamGain.all_owners_preserved_iff
#print axioms ReciprocalSeam.SeamGain.cut_minus_enclosed_write
#print axioms ReciprocalSeam.SeamGain.one_endpoint_cut
#print axioms ReciprocalSeam.SeamGain.both_endpoints_cut
#print axioms ReciprocalSeam.SeamGain.gauss_cut
#print axioms ReciprocalSeam.SeamGain.cuts_agree_iff
#print axioms ReciprocalSeam.SeamGain.one_endpoint_from_gauss
