import Std

/-!
Three tagged weak entries and one calibrated probe. Coordinates index the
unique minority among the three. Apply these integer identities separately
to each real and imaginary part, after clearing a common denominator.
The booked common port contributes an amplitude factor 1/3 per use.
-/

namespace ReciprocalSeam.WeakCurrent

abbrev Triple := Int × Int × Int

def total (x : Triple) : Int := x.1 + x.2.1 + x.2.2

def power (x : Triple) : Int :=
  x.1 * x.1 + x.2.1 * x.2.1 + x.2.2 * x.2.2

/-- Input minority i remains where it is. Swapping either majority with
the probe leaves the other majority as the new minority. -/
def transfer (x : Triple) : Triple :=
  (x.2.1 + x.2.2, x.1 + x.2.2, x.1 + x.2.1)

/-- A fresh upper probe can now be lowered only at the sole remaining lower. -/
theorem twice (x : Triple) : total (transfer x) = 2 * total x := by
  simp only [total, transfer]
  omega

theorem flip_power (x : Triple) :
    power (transfer x) = power x + total x * total x := by
  simp only [power, transfer, total]
  grind

theorem endpoint (x : Triple) :
    total (transfer x) = 0 ↔ total x = 0 := by
  rw [twice]
  omega

theorem unit_doublet (x : Triple) (h : total x = 0) :
    transfer x = (-x.1, -x.2.1, -x.2.2) ∧ transfer (transfer x) = x ∧
    power (transfer x) = power x := by
  rw [flip_power, h]
  rcases x with ⟨a,b,c⟩
  simp only [total, transfer, Prod.mk.injEq] at *
  omega

/-- The no-flip amplitude in the common port is the input itself, from the
one site identical to the probe. Therefore darkness tests *both* the
doublet and the relative sign between the two unobserved probe branches. -/
def cancels (x y : Triple) : Prop :=
  x.1 + (transfer y).1 = 0 ∧ x.2.1 + (transfer y).2.1 = 0 ∧
  x.2.2 + (transfer y).2.2 = 0

theorem blind_port (n c : Triple) :
    cancels n c ∧ cancels c n ↔ n = c ∧ total n = 0 := by
  rcases n with ⟨a,b,d⟩
  rcases c with ⟨u,v,w⟩
  simp only [cancels, total, transfer, Prod.mk.injEq]
  omega

/-- The three cyclically directed pair sources carry one redundancy. -/
def combine (a b c : Int) : Triple := (a-c, b-a, c-b)

theorem source_kernel (a b c : Int) :
    combine a b c = (0,0,0) ↔ a = b ∧ b = c := by
  simp only [combine, Prod.mk.injEq]
  omega

theorem source_span (x : Triple) :
    total x = 0 ↔ ∃ a b, combine a b 0 = x := by
  rcases x with ⟨u,v,w⟩
  constructor
  · intro h
    refine ⟨u, -w, ?_⟩
    simp only [total, combine, Prod.mk.injEq] at *
    omega
  · rintro ⟨a,b,h⟩
    simp only [total, combine, Prod.mk.injEq] at *
    omega

/-- A diagonal energy tag preserves the entire collective doublet sector
precisely when it assigns equal values to the three minority placements. -/
def diagonal (e x : Triple) : Triple := (e.1*x.1, e.2.1*x.2.1, e.2.2*x.2.2)

theorem diagonal_test (e : Triple) :
    (∀ x, total x = 0 → total (diagonal e x) = 0) ↔
    e.1 = e.2.1 ∧ e.2.1 = e.2.2 := by
  constructor
  · intro h
    have p := h (1,-1,0) (by decide)
    have q := h (0,1,-1) (by decide)
    simp [total, diagonal] at p q
    omega
  · rintro ⟨h,k⟩ x hx
    simp only [total, diagonal, h, k, ← Int.mul_add]
    rw [show x.1 + x.2.1 + x.2.2 = 0 from hx, Int.mul_zero]

end ReciprocalSeam.WeakCurrent
