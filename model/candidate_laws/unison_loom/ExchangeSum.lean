import Std

/-! Algebra behind the Loom exchange and return comparisons. Probabilities,
transport, the clock response and the separation of candidate roots are
hypotheses. The return experiment uses an additional instrument. -/
namespace Loom.ExchangeSum

section
variable {K : Type} [Lean.Grind.CommRing K]

/-- With z the native phasor and b its conjugate, matching the real part
after division by w gives the hypothesis on clearing the unit denominator. -/
theorem roots (z b w : K) (h : z + b*w*w = (z+b)*w) :
    (w-1)*(b*w-z) = 0 := by grind

/-- Two allowed pairs give the same total. Every cross comparison other
than the one between the native roots is separated. -/
theorem intersect (x y r s t u : K)
    (left : x = 1 ∨ x = r ∨ x = s ∨ x = r*s)
    (right : y = 1 ∨ y = t ∨ y = u ∨ y = t*u)
    (apart : ∀ a b : K, (a = r ∨ a = s ∨ a = r*s) →
              (b = t ∨ b = u ∨ b = t*u) → a ≠ b)
    (same : x = y) : x = 1 := by
  by_cases hx : x = 1
  · exact hx
  · have l : x = r ∨ x = s ∨ x = r*s := left.resolve_left hx
    have q : y = t ∨ y = u ∨ y = t*u := right.resolve_left (by grind)
    exact (apart x y l q same).elim

/-- Work additively in turns. The three deviations in the sums from
ages (1,1), (1,2), (2,2) are integer turns e, f, g respectively. -/
theorem recover (a b c t e f g : K)
    (h11 : c = 2*t+e) (h12 : c+b = 3*t+f) (h22 : c+b+a = 4*t+g) :
    a = t+g-f ∧ b = t+f-e := by
  constructor
  · calc
      a = (c+b+a)-(c+b) := by grind
      _ = (4*t+g)-(3*t+f) := by rw [h22, h12]
      _ = t+g-f := by grind
  · calc
      b = (c+b)-c := by grind
      _ = (3*t+f)-(2*t+e) := by rw [h12, h11]
      _ = t+f-e := by grind

/-- Opposite central shifts can absorb an arbitrary redistribution. -/
theorem reassign (a b r h : K) :
    a+h+(r-h) = a+r ∧ b-h-(r-h) = b-r := by constructor <;> grind

/-- Three consecutive measured legs. Closed paths remove all home offsets.
Each lower period lost on a flight contributes one turn to the deficit. -/
theorem closed (x y z p q r a b c freq period : K)
    (cycle : freq*period = 1)
    (first : a = 1+(y-x-p)*period)
    (second : b = 1+(z-y-q)*period)
    (third : c = 1+(x-z-r)*period) :
    freq*(3-(a+b+c)) = p+q+r := by
  calc
    _ = (p+q+r)*(freq*period) := by grind
    _ = _ := by rw [cycle]; grind

/-- For two routes with the same duration, any common phase cancels,
including arbitrary winding. -/
theorem compare (x ratio : K) :
    (x-2*ratio)-(x-6*ratio) = 4*ratio := by grind

end

/-- In units of half turns, a reciprocal comparison leaves two integers
u and v. An odd signed cycle length gives an even first discrepancy.
A shared directed link then gives the same parity for the second one. -/
theorem parity (u v n k h : Int) (cycle : (2*n+1)*u = 2*k)
    (bridge : v-u = 2*h) : (∃ i : Int, u = 2*i) ∧ (∃ j : Int, v = 2*j) := by
  have even : u = 2*(k-n*u) := by grind
  exact ⟨⟨k-n*u, even⟩, ⟨k-n*u+h, by omega⟩⟩

end Loom.ExchangeSum
