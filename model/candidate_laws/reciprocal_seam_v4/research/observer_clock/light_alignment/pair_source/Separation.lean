import Init

/-!
Empty-background field cost. Each signed entry is (flux divided
by three, difference in the two handoff counts). Conservation
identifies the sum of products with the handoff distance.
-/
namespace ReciprocalSeam.Guide.Source

def bounded (e : Int × Int) : Prop := -1 ≤ e.2 ∧ e.2 ≤ 1

theorem edge (a b : Int) (lo : -1 ≤ b) (hi : b ≤ 1) :
    a * b ≤ a * a := by
  by_cases h : a = 0
  · simp [h]
  by_cases p : 0 ≤ a
  · exact Int.mul_le_mul_of_nonneg_left (by omega) p
  · have aux : 0 ≤ (-a) * (b-a) :=
      Int.mul_nonneg (by omega) (by omega)
    rw [Int.neg_mul, Int.mul_sub] at aux
    omega

def squares (e : Int × Int) : Int := (3*e.1)*(3*e.1)
def flow (e : Int × Int) : Int := e.1*e.2

theorem network (xs : List (Int × Int)) (valid : ∀ e ∈ xs, bounded e) :
    9 * (xs.map flow).sum ≤ (xs.map squares).sum := by
  induction xs with
  | nil => simp
  | cons a xs ih =>
    have h := valid a (by simp)
    have h1 := edge a.1 a.2 h.1 h.2
    have h2 := ih (fun e he => valid e (by simp [he]))
    simp only [List.map_cons, List.sum_cons, squares, flow]
    have eq : 3*a.1*(3*a.1) = 9*(a.1*a.1) := by grind
    omega

open Lean.Grind
variable {F : Type} [CommRing F]

/-- Difference of two complex returns gives the square of the
carrier phase times the single-transfer probability. In the
intermediate expression i represents the imaginary unit. -/
theorem carrier (c b i t : F) (unit : i*i = -1) :
    (t*(c+i*b))^2-t^2*(2*c^2-1+2*i*c*b) =
    t^2*(1-c^2-b^2) := by grind

/-- Only the sum of two common charge prices enters a joint hold. -/
theorem opposite (x y z : F) : (x+z)+(y-z) = x+y := by grind

/-- For p' = p - BᵀE and E' = E + Bp', let q = E·Bp', t = |Bp'|²,
z = |p'|². The mixed products u = p·p' and v = p'·p'' combine with
the successive electric squares x,y to give a fixed comparison. -/
theorem freeBalance (x y z u v t q : F)
    (first : u = z+q) (second : y = x+2*q+t) (third : v = z-q-t) :
    x+u = y+v := by grind

/-- Four prices built out of separate left and right terms have zero
mixed change, whatever reference prices were supplied. -/
theorem independent (a b c d : F) :
    (a+c)+(b+d)-(a+d)-(b+c) = 0 := by grind

/-- Each dyadic edge contributes a square to the difference between
the feasible field bill and the potential lower bound. -/
theorem dual (e t : F) :
    e^2 - (2*e*t-t^2) = (e-t)^2 := by grind

end ReciprocalSeam.Guide.Source
