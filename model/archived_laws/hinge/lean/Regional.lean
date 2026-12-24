import Thermodynamics.CapFirstLaw

/-!
# Hinge · three reversal counts

The four bits in order are reversals on 4–2, 2–0, 0–1 and 1–3. On the
uniform reference the remaining seven independent bits contribute the
same factor to every multiplicity. The empirical premise that delivered
words give these counts is tested separately in test_balance.py.
-/

set_option autoImplicit false
namespace Hinge.Regional

open OPH.Thermodynamics

abbrev Mask := Bool × Bool × Bool × Bool
abbrev Counts := ℕ × ℕ × ℕ

/-- Incident reversal counts at cells 2, 0 and 1 in this order. -/
def counts : Mask → Counts
  | (x, y, z, t) => (x.toNat + y.toNat, y.toNat + z.toNat, z.toNat + t.toNat)

def support : Finset Counts := Finset.univ.image counts
abbrev Record := ↥support

def multiplicity (r : Counts) : ℕ :=
  (Finset.univ.filter fun m : Mask => counts m = r).card

/-- Eight times the candidate cost in bits, using only the three readings. -/
def eightCost (r : Counts) : ℤ :=
  let u : ℤ := r.1 - (1 : ℤ)
  let v : ℤ := r.2.1 - (1 : ℤ)
  let w : ℤ := r.2.2 - (1 : ℤ)
  25 + 2 * (3*u^2 + 4*v^2 + 3*w^2 - 4*u*v - 4*v*w + 2*u*w)
    - (2*u^2 - 1) * (2*w^2 - 1)

theorem support_size : support.card = 15 := by decide +kernel

theorem table (r : Record) :
    multiplicity r.val = (if r.val = (1,1,1) then 2 else 1) ∧
    eightCost r.val = (if r.val = (1,1,1) then 24 else 32) := by
  obtain ⟨r, hr⟩ := r
  change multiplicity r = (if r = (1,1,1) then 2 else 1) ∧
    eightCost r = (if r = (1,1,1) then 24 else 32)
  obtain ⟨⟨x, y, z, t⟩, _, rfl⟩ := Finset.mem_image.mp hr
  cases x <;> cases y <;> cases z <;> cases t <;> decide +kernel

noncomputable section

def reference (r : Record) : ℝ := (multiplicity r.val : ℝ) / 16
def bits (r : Record) : ℝ := (eightCost r.val : ℝ) / 8

theorem reference_pos (r : Record) : 0 < reference r := by
  rw [reference, (table r).1]
  split <;> norm_num

theorem bits_pos (r : Record) : 0 < bits r := by
  rw [bits, (table r).2]
  split <;> norm_num

theorem reference_sum : ∑ r : Record, reference r = 1 := by
  have mass : ∑ r : Record, multiplicity r.val = 16 := by decide +kernel
  unfold reference
  rw [← Finset.sum_div, ← Nat.cast_sum, mass]
  norm_num

/-- Convert the measured cost in bits to natural logarithms. -/
theorem modular_cost (r : Record) :
    -Real.log (reference r) = bits r * Real.log 2 := by
  have h : Real.log 16 = 4 * Real.log 2 := by
    convert Real.log_pow (2 : ℝ) 4 using 1
    norm_num
  rw [reference, bits, (table r).1, (table r).2]
  split <;> rw [Real.log_div (by norm_num) (by norm_num), h] <;> norm_num <;> ring

/-- Exact identity for a changed law on the same observed support.
The KL remainder is retained. No identification of a physical cap is made. -/
theorem regional_first_law (p : Record → ℝ) :
    shannon p - shannon reference =
      (∑ r, p r * (bits r * Real.log 2)) -
      (∑ r, reference r * (bits r * Real.log 2)) - kl p reference := by
  simpa only [modular_cost] using cap_firstLaw_exact p reference reference_pos

end

#print axioms support_size
#print axioms table
#print axioms reference_pos
#print axioms bits_pos
#print axioms reference_sum
#print axioms modular_cost
#print axioms regional_first_law
end Hinge.Regional
