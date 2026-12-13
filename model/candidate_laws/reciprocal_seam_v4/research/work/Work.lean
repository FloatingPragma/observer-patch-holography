import Mathlib.Data.Finset.Card
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two holders compare a signed electric reading in thirds and a local
reserve in eighteenths. These are implications for a proposed instrument.
The allowed levels and the reserve reader are supplied. -/
namespace ReciprocalSeamV4.Work

structure Reading (α : Type*) where
  left : α
  right : α
  f : ℤ
  B : ℤ

variable {α : Type*} (q : α → ℤ) (levels : Finset ℤ) (x : Reading α)

def price (x : Reading α) : ℤ := x.f ^ 2 + x.B

def boundary (x : Reading α) : ℤ × ℤ :=
  (q x.left - x.f, q x.right + x.f)

/-- Pay the electric difference for any proposed pair of outgoing labels. -/
def write (l r : α) : Reading α :=
  let f := x.f + q l - q x.left
  ⟨l, r, f, price x - f ^ 2⟩

theorem write_price (l r : α) : price (write q x l r) = price x := by
  simp only [write, price]
  ring

theorem write_boundary (l r : α) (h : q l + q r = q x.left + q x.right) :
    boundary q (write q x l r) = boundary q x := by
  simp only [write, boundary, Prod.mk.injEq]
  constructor <;> omega

/-- Given outgoing labels, the two readings follow from the left
boundary and total price alone. -/
theorem unique (y : Reading α) (h : boundary q y = boundary q x)
    (p : price y = price x) : y = write q x y.left y.right := by
  have f : y.f = x.f + q y.left - q x.left := by
    have left := congrArg Prod.fst h
    simp only [boundary] at left
    omega
  have b : y.B = price x - y.f ^ 2 := by
    rw [← p, price]
    ring
  cases y
  simp only [write] at *
  rw [f] at b
  simp only [f, b]

def exchange : Reading α := write q x x.right x.left

def paid : Reading α :=
  if (exchange q x).B ∈ levels then exchange q x else x

theorem refused (h : (exchange q x).B ∉ levels) : paid q levels x = x :=
  if_neg h

theorem valid (h : x.B ∈ levels) : (paid q levels x).B ∈ levels := by
  unfold paid
  split <;> assumption

theorem preserves : price (paid q levels x) = price x ∧
    boundary q (paid q levels x) = boundary q x := by
  unfold paid
  split
  · exact ⟨write_price q x _ _, write_boundary q x _ _ (add_comm _ _)⟩
  · exact ⟨rfl, rfl⟩

theorem exchange_twice : exchange q (exchange q x) = x := by
  cases x
  simp only [exchange, write, price, Reading.mk.injEq, true_and]
  constructor <;> ring

theorem involutive (h : x.B ∈ levels) : paid q levels (paid q levels x) = x := by
  by_cases yes : (exchange q x).B ∈ levels
  · rw [show paid q levels x = exchange q x from if_pos yes]
    simp only [paid, exchange_twice, if_pos h]
  · rw [refused q levels x yes, refused q levels x yes]

/-- The two holders agree when they reverse orientation. -/
def reverse (x : Reading α) : Reading α := ⟨x.right, x.left, -x.f, x.B⟩

theorem orientation : paid q levels (reverse x) = reverse (paid q levels x) := by
  have rev : exchange q (reverse x) = reverse (exchange q x) := by
    simp only [exchange, write, price, reverse, Reading.mk.injEq, true_and]
    constructor <;> ring
  unfold paid
  rw [rev]
  by_cases yes : (exchange q x).B ∈ levels <;> simp [reverse, yes]

/-- For the strict write on 16–12 the incoming flux is +3. If both
outgoing fluxes +3 and 0 balance the same input, the reserve must
resolve two prices separated by nine eighteenths. -/
theorem strict_bound (b u v : ℤ) (hu : u ∈ levels) (hv : v ∈ levels)
    (p : 3 ^ 2 + u = 3 ^ 2 + b) (r : 0 ^ 2 + v = 3 ^ 2 + b) :
    u = b ∧ v = b + 9 ∧ 1 < levels.card := by
  refine ⟨by omega, by omega, Finset.one_lt_card.mpr ⟨u, hu, v, hv, ?_⟩⟩
  omega

theorem strict_pair (b : ℤ) :
    ({b, b + 9} : Finset ℤ).card = 2 ∧
    3 ^ 2 + b = 0 ^ 2 + (b + 9) := by
  have h : b ≠ b + 9 := by omega
  simp [h]
  omega

assert_no_sorry write_price
assert_no_sorry write_boundary
assert_no_sorry unique
assert_no_sorry refused
assert_no_sorry valid
assert_no_sorry preserves
assert_no_sorry involutive
assert_no_sorry orientation
assert_no_sorry strict_bound
assert_no_sorry strict_pair
end ReciprocalSeamV4.Work
