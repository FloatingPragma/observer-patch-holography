import Mathlib.Tactic

namespace ReciprocalSeam.WindingClock

/-- The field meter reads in thirds of e. One clockwise tour of a lower
    writes +3 on each of the six enrolled gateways. -/
theorem echo_work (E : Fin 6 → ℚ) (w : ℚ) :
    (∑ i, ((E i+3*w)^2 - (E i)^2))/36 =
      3*w^2/2 + w*(∑ i, E i)/6 := by
  simp only [Fin.sum_univ_succ]
  ring

def work (g w : ℚ) : ℚ := 3*w^2/2 + g*w/6

/-- The winding energies form a strictly convex sequence for every
    baseline circulation. -/
theorem second_difference (g w : ℚ) :
    work g (w+1) - 2*work g w + work g (w-1) = 3 := by
  unfold work
  ring

/-- If |g| < 9, the observed span cannot lie in the indicated open
    laboratory enclosure for integral g. -/
theorem low_integral_span (g : ℤ) (h : g < 9) :
    ¬ ((1689:ℚ)/100 < (9+g)/(9-g) ∧ (9+(g:ℚ))/(9-g) < 169/10) := by
  have den : 0 < 9-(g:ℚ) := by exact_mod_cast sub_pos.mpr h
  rintro ⟨lo,hi⟩
  rw [lt_div_iff₀ den] at lo
  rw [div_lt_iff₀ den] at hi
  have a : (7:ℚ) < g := by linarith
  have b : (g:ℚ) < 8 := by linarith
  have aa : (7:ℤ) < g := by exact_mod_cast a
  have bb : g < (8:ℤ) := by exact_mod_cast b
  omega

/-- If |g| > 9, the other possible ordered span also misses the laboratory
    enclosure. At |g| = 9 two readings coincide. -/
theorem high_integral_span (g : ℤ) (h : 9 < g) :
    ¬ ((1689:ℚ)/100 < 2*g/(g-9) ∧ 2*(g:ℚ)/(g-9) < 169/10) := by
  have den : 0 < (g:ℚ)-9 := by exact_mod_cast sub_pos.mpr h
  rintro ⟨lo,hi⟩
  rw [lt_div_iff₀ den] at lo
  rw [div_lt_iff₀ den] at hi
  have a : (10:ℚ) < g := by linarith
  have b : (g:ℚ) < 11 := by linarith
  have aa : (10:ℤ) < g := by exact_mod_cast a
  have bb : g < (11:ℤ) := by exact_mod_cast b
  omega

end ReciprocalSeam.WindingClock
