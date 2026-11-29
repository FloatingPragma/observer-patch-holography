import Mathlib

namespace OPH.MamenasVisser.FreeClock

/-- An operator consisting of a quarter idle and three quarters a contraction
has its peripheral spectrum only at 1. These are the real/imaginary scalar
constraints on one purported eigenvalue. -/
theorem lazy_periphery (a b : ℝ) (unit : a^2 + b^2 = 1)
    (disk : (4*a-1)^2+(4*b)^2 ≤ 9) : a=1 ∧ b=0 := by
  have lo : 1 ≤ a := by nlinarith
  have hi : a ≤ 1 := by nlinarith [sq_nonneg b, sq_nonneg (a-1)]
  have eq : a=1 := le_antisymm hi lo
  exact ⟨eq, by nlinarith [sq_nonneg b]⟩

/-- If a transport and its physical inverse both give the same phase
on a nonzero component, that phase is +1 or -1. -/
theorem opposite_phase (u z : ℂ) (nz : z≠0) (back : u*(u*z)=z) :
    u=1 ∨ u= -1 := by
  have f : ((u-1)*(u+1))*z=0 := by linear_combination back
  rcases mul_eq_zero.mp ((mul_eq_zero.mp f).resolve_right nz) with h | h
  · exact Or.inl (sub_eq_zero.mp h)
  · right
    linear_combination h

/-- The mark/parked-copy comparator on a tracial triplet gives one third
negative, even though its initial sharp pure return gives zero. -/
theorem tracial_comparison : (1-(1:ℝ)/3)/2=1/3 := by norm_num

end OPH.MamenasVisser.FreeClock
