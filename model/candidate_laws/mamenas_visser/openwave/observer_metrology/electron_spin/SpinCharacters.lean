import Mathlib.Data.Int.Basic

namespace OPH.MamenasVisser.ElectronSpin

/-- Exact arithmetic for a + b φ with φ² = 1 + φ. -/
abbrev Golden := Int × Int

def add (x y : Golden) : Golden := (x.1 + y.1, x.2 + y.2)
def sub (x y : Golden) : Golden := (x.1 - y.1, x.2 - y.2)
def mul (x y : Golden) : Golden :=
  (x.1*y.1 + x.2*y.2, x.1*y.2 + x.2*y.1 + x.2*y.2)

/-- Character of Symⁿ of the physical doublet in terms of its trace. -/
def symChar : Nat → Golden → Golden
  | 0, _ => (1, 0)
  | 1, x => x
  | n+2, x => sub (mul x (symChar (n+1) x)) (symChar n x)

/-- For odd n the two lifts have equal products of characters.
    Traces on rotations of order 1,2,3,5,5 are 2,0,1,φ,φ−1.
    The order-two rotations make no contribution. -/
def charSum (n : Nat) : Golden :=
  let weighted := fun count x => mul (count, 0) (mul x (symChar n x))
  add (add (weighted 1 (2,0)) (weighted 20 (1,0)))
      (add (weighted 12 (0,1)) (weighted 12 (-1,1)))

/-- The ordinary spin-1/2, spin-3/2 and spin-11/2 representations contain
    respectively one, zero and one copy of the defining binary doublet. -/
theorem multiplicity_numerators :
    charSum 1 = (60,0) ∧ charSum 3 = (0,0) ∧ charSum 11 = (60,0) := by decide

end OPH.MamenasVisser.ElectronSpin
