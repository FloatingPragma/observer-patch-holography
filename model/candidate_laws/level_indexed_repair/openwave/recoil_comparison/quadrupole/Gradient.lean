import Mathlib

namespace OPH.DeuteronGradient

/-- A scalar drift and a term odd in the spin projection cancel from the three lines. -/
theorem alignment_contrast (scalar vector k : ℝ) :
    (((scalar + vector + k) + (scalar - vector + k))/2 -
     (scalar - 2*k))/3 = k := by ring

/-- Spin splitting and work on a reference charge, read on one common meter. -/
theorem charge_ratio {d scale e g q line work : ℝ} (hd : d ≠ 0) (hs : scale ≠ 0)
    (he : e ≠ 0) (hg : g ≠ 0)
    (hl : line = scale * e*g*q/6) (hw : work = scale * 2*e*g*d^2/3) :
    4*d^2*line/work = q := by
  rw [hl, hw]
  field_simp
  ring

/-- On the six regular-icosahedron lines the two even ranks have identical responses. -/
theorem angular_alias (z : ℝ) :
    (35*z^2 - 30*z + 3)/8 - (3*z-1)/2 = 7/8*(z-1)*(5*z-1) := by ring

/-- The trace-free dyad Gram matrix rescales the centering projection. This
reconstructs all six projected readings with zero average. -/
theorem reconstruct (y : Fin 6 → ℝ) (hy : ∑ j, y j = 0) (i : Fin 6) :
    (5/4 : ℝ) * ∑ j, ((if i = j then (4/5 : ℝ) else 0) - 2/15) * y j = y i := by
  simp_rw [sub_mul, Finset.sum_sub_distrib, ← Finset.mul_sum, hy, mul_zero, sub_zero]
  simp only [ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, if_true]
  ring

end OPH.DeuteronGradient
