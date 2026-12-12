import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! A conditional test on two letters of the *same* even exterior packet.
The five occupancy bits denote three colours and the two weak labels.
This proves a restriction on a putative invariant pairing. Neither a
nonzero physical pairing nor a vacuum source is assumed by the law. -/

namespace ReciprocalSeam.PacketPairing

/-- The two- and four-element subsets of five labels. -/
structure Letter where
  red : Fin 2
  green : Fin 2
  blue : Fin 2
  upper : Fin 2
  lower : Fin 2
  degree :
    red.val + green.val + blue.val + upper.val + lower.val = 2 ∨
    red.val + green.val + blue.val + upper.val + lower.val = 4

def colours (x : Letter) : ℕ := x.red.val + x.green.val + x.blue.val

def load (x : Letter) : ℕ := colours x + x.upper.val + x.lower.val

noncomputable def weight (c u v : ℝ) (x : Letter) : ℝ :=
  colours x * c + x.upper.val * u + x.lower.val * v

/-- Invariance under the colour centre requires this much. The full
colour contraction imposes further conditions on matrix entries. -/
def CentreAllowed (x y : Letter) : Prop := 3 ∣ colours x + colours y

private theorem degree_cases (x : Letter) : load x = 2 ∨ load x = 4 :=
  x.degree

/-- Eight possible totals for a centre-neutral entry. -/
private abbrev Counts (k a b : ℕ) : Prop :=
    (k = 0 ∧ a = 2 ∧ b = 2) ∨
    (k = 3 ∧ a = 0 ∧ b = 1) ∨ (k = 3 ∧ a = 1 ∧ b = 0) ∨
    (k = 3 ∧ a = 1 ∧ b = 2) ∨ (k = 3 ∧ a = 2 ∧ b = 1) ∨
    (k = 6 ∧ a = 2 ∧ b = 0) ∨
    (k = 6 ∧ a = 1 ∧ b = 1) ∨ (k = 6 ∧ a = 0 ∧ b = 2)

private theorem census : ∀ (k : Fin 7) (a b : Fin 3), 3 ∣ k.val →
    (k.val = 6 → a.val + b.val = 2) →
    (k.val + a.val + b.val = 4 ∨ k.val + a.val + b.val = 6 ∨
     k.val + a.val + b.val = 8) → Counts k.val a.val b.val := by
  decide +kernel

private theorem counts (x y : Letter) (h : CentreAllowed x y) :
    Counts (colours x + colours y) (x.upper.val + y.upper.val)
      (x.lower.val + y.lower.val) := by
  have dx := x.degree
  have dy := y.degree
  refine census ⟨_, by unfold colours; omega⟩ ⟨_, by omega⟩ ⟨_, by omega⟩ h ?_ ?_
  · dsimp only [colours]
    omega
  · dsimp only [colours]
    omega

/-- One neutral pair of letters in the allowed colour sector suffices. -/
theorem neutral_entry (c u v : ℝ) (x y : Letter)
    (balance : 3 * c + u + v = 0) (colour : c ≠ 0)
    (centre : CentreAllowed x y) (neutral : weight c u v x + weight c u v y = 0) :
    u = 0 ∨ v = 0 := by
  have total :
      (↑(colours x + colours y) : ℝ) * c +
      ↑(x.upper.val + y.upper.val) * u + ↑(x.lower.val + y.lower.val) * v = 0 := by
    simp only [Nat.cast_add, add_mul]
    unfold weight at neutral
    linarith
  have options := counts x y centre
  unfold Counts at options
  rcases options with
    ⟨k,a,b⟩ | ⟨k,a,b⟩ | ⟨k,a,b⟩ | ⟨k,a,b⟩ | ⟨k,a,b⟩ |
    ⟨k,a,b⟩ | ⟨k,a,b⟩ | ⟨k,a,b⟩ <;>
    rw [k,a,b] at total <;> norm_num at total
  · exfalso; apply colour; linarith
  · left; linarith
  · right; linarith
  · right; linarith
  · left; linarith
  · right; linarith
  · exfalso; apply colour; linarith
  · left; linarith

/-- The diagonal electric Ward equation on one complex pairing entry.
An ordinary number-preserving matrix element would have a difference
of charges. Both indices here transform on the same side. -/
theorem whole_of_pairing (c u v : ℝ) (x y : Letter) (entry : ℂ)
    (balance : 3 * c + u + v = 0) (colour : c ≠ 0)
    (centre : CentreAllowed x y) (seen : entry ≠ 0)
    (ward : ((weight c u v x + weight c u v y : ℝ) : ℂ) * entry = 0) :
    u + v ≠ 0 ∧ ((u = 0 ∧ v = u + v) ∨ (v = 0 ∧ u = u + v)) := by
  have neutral := Complex.ofReal_eq_zero.mp ((mul_eq_zero.mp ward).resolve_right seen)
  constructor
  · intro h
    apply colour
    linarith
  rcases neutral_entry c u v x y balance colour centre neutral with hu | hv
  · exact Or.inl ⟨hu, by rw [hu, zero_add]⟩
  · exact Or.inr ⟨hv, by rw [hv, add_zero]⟩

/-- The allowed singlet test genuinely has solutions. Pairing the weak
double with three colours and one weak label tests that label's weight. -/
theorem singlet_checks (c u v : ℝ) (balance : 3 * c + u + v = 0) :
    let d : Letter := ⟨0,0,0,1,1, by decide⟩
    let a : Letter := ⟨1,1,1,1,0, by decide⟩
    let b : Letter := ⟨1,1,1,0,1, by decide⟩
    CentreAllowed d a ∧ CentreAllowed d b ∧
    weight c u v d + weight c u v a = u ∧
    weight c u v d + weight c u v b = v := by
  norm_num [CentreAllowed, weight, colours]
  constructor <;> linarith

/-- A pair creation from blank slots cannot conserve literal material
load, even if either side may add any number of five-stock determinants. -/
theorem no_blank_to_pair (x y : Letter) (n m : ℕ) :
    5 * n ≠ load x + load y + 5 * m := by
  have hx := degree_cases x
  have hy := degree_cases y
  omega

/-- The same obstruction for conversion into the complementary subset. -/
theorem no_letter_to_dual (x y : Letter) (n m : ℕ) :
    load x + 5 * n ≠ (5 - load y) + 5 * m := by
  have hx := degree_cases x
  have hy := degree_cases y
  omega

end ReciprocalSeam.PacketPairing

#print axioms ReciprocalSeam.PacketPairing.neutral_entry
#print axioms ReciprocalSeam.PacketPairing.whole_of_pairing
#print axioms ReciprocalSeam.PacketPairing.singlet_checks
#print axioms ReciprocalSeam.PacketPairing.no_blank_to_pair
#print axioms ReciprocalSeam.PacketPairing.no_letter_to_dual
