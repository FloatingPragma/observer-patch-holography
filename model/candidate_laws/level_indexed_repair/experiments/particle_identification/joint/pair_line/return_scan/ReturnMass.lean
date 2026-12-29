import Mathlib.Tactic

/-! Elastic reversals in one target rest frame, in units c = 1.
Collimation, isolation and the total energies of the same projectile
are physical calibration premises. -/
namespace OPH.ReturnMass

private theorem momentum_sum {x y m b p q : ℝ}
    (loss : x ≠ y) (first : p^2 = x^2-b) (last : q^2 = y^2-b)
    (target : (x+m)*(x-y) = p*(p-q)) : (x+m)*(p+q)=p*(x+y) := by
  have shell : (p-q)*(p+q)=(x-y)*(x+y) := by nlinarith only [first,last]
  apply mul_left_cancel₀ (sub_ne_zero.mpr loss)
  linear_combination (p+q)*target + p*shell

/-- Squaring the target final four-momentum gives the last hypothesis.
The two projectile mass shells then fix the energy relation. -/
theorem elastic {x y m b p q : ℝ}
    (loss : x ≠ y) (first : p^2 = x^2-b) (last : q^2 = y^2-b)
    (target : (x+m)*(x-y) = p*(p-q)) :
    2*m*x*y = (m^2+b)*(x-y)+2*m*b := by
  have h := momentum_sum loss first last target
  have recoil : (x+m)^2*(x-y)=(x^2-b)*(x-y+2*m) := by
    linear_combination (x+m)*target - p*h + (x-y+2*m)*first
  linear_combination -recoil

theorem reflected_momentum {x y m b p q : ℝ} (total : x+m ≠ 0)
    (loss : x ≠ y) (first : p^2 = x^2-b) (last : q^2 = y^2-b)
    (target : (x+m)*(x-y) = p*(p-q)) :
    q*(2*m*x+m^2+b)=p*(b-m^2) := by
  have h := momentum_sum loss first last target
  have e := elastic loss first last target
  apply mul_left_cancel₀ total
  linear_combination (2*m*x+m^2+b)*h + p*e

/-- A genuine backward flight selects the heavier of two algebraic
target roots through the sign of the outgoing longitudinal momentum. -/
theorem backward_selects {p q m b den : ℝ} (incoming : 0 < p)
    (backward : q < 0) (positive : 0 < den)
    (direction : q * den = p * (b-m^2)) : b < m^2 := by
  have neg : p*(b-m^2)<0 := direction ▸ mul_neg_of_neg_of_pos backward positive
  by_contra! h
  exact (not_lt_of_ge (mul_nonneg incoming.le (sub_nonneg.mpr h))) neg

/-- Two different incident energies on the same B target determine
the squared projectile mass and the effective target parameter k. -/
theorem two_strengths {x z v w b k : ℝ}
    (high : x*z=b+k*(x-z)) (low : v*w=b+k*(v-w)) :
    b*((x-z)-(v-w))=v*w*(x-z)-x*z*(v-w) ∧
    k*((x-z)-(v-w))=x*z-v*w := by
  constructor
  · linear_combination (v-w)*high - (x-z)*low
  · linear_combination low-high

/-- A free resting target gains strictly more kinetic energy on the higher
input. This conclusion needs no comparison between different target species. -/
theorem more_recoil {x z v w b k : ℝ} (ordered : v < x) (positive : 0 < v)
    (mass : 0 ≤ b) (scale : 0 < k)
    (high : x*z=b+k*(x-z)) (low : v*w=b+k*(v-w)) :
    v-w < x-z := by
  have hx : 0 < x := lt_trans positive ordered
  have formula : ((x-z)-(v-w))*((x+k)*(v+k)) = (x-v)*(x*v+k*x+k*v+b) := by
    linear_combination (x+k)*low - (v+k)*high
  have product_pos : 0 < ((x-z)-(v-w))*((x+k)*(v+k)) := by
    rw [formula]
    exact mul_pos (sub_pos.mpr ordered) (by positivity)
  by_contra! h
  exact (not_lt_of_ge (mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr h)
                         (by positivity))) product_pos

/-- When the A return reaches B without changing energy, the zero-mass
test uses three returns from the same starting line. -/
theorem harmonic {x y z w b k : ℝ}
    (high : x*z=b+k*(x-z)) (low : y*w=b+k*(y-w)) :
    b*(x+w-y-z)=w*(x*y+x*z-y*z)-x*y*z := by
  linear_combination (y-w)*high - (x-z)*low

theorem sample {b k : ℝ}
    (one : 1*(1/2:ℝ)=b+k*(1-1/2))
    (after : (1/3:ℝ)*(1/4)=b+k*(1/3-1/4)) : b=0 ∧ k=1 := by
  constructor <;> linarith

end OPH.ReturnMass
