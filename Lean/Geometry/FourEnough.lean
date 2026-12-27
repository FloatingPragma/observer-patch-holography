import Geometry.FourReadings
import Geometry.InsideOutCoordinates
import Mathlib.Analysis.Normed.Group.Constructions
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Four readings: four dimensions are enough

WHAT IS READ.  Codes in `ℝ⁴` (`OPH.InsideOut.Four = Fin 4 → ℝ`) with the norm of the largest
coordinate difference: the norm of `Fin 4 → ℝ` in the library is the largest absolute value of the
four coordinates, so `dist x a = max_j |x_j - a_j|`.  The counts of Theorem "Inside-out coordinates"
(`OPH.InsideOut.read`) and the readings of Theorem "Four readings" (`OPH.FourReadings.Readings`).

WHAT IS ASSUMED.  Nothing beyond these definitions.

WHAT IS PROVED (the last sentence of Theorem `thm:four` of the executable paper, "Four are enough
for counts that are the largest coordinate difference of codes in `ℝ⁴`").
* `top_eq_max`, `low_eq_min`: the largest and the smallest entry of a code.
* `read_norm`, `read_dist`: a count that reads a home on either side is the largest coordinate
  difference between the code of the home and the code of the observer, the distance of the normed
  space `Fin 4 → ℝ`.  So the counts of `thm:insideout` are distances between points of one real
  normed space, the premise of `thm:four`.
* `readings_in_four`: six integer codes in `ℝ⁴`, `a₀ = (1, -1, 1, 1)`, `a₁ = (1, 1, -1, 1)`,
  `a₂ = (1, 1, 1, -1)`, `z = (4, 2, 2, 2)`, `x = (4, 2, 5, 5)`, `y = (4, 5, 2, 2)`, with the
  observer at the origin, satisfy every hypothesis of `thm:four` with the largest coordinate
  difference as distance, including `‖z‖ < 2 (‖x‖ - ‖x - z‖) + (‖y‖ - ‖y - z‖)` (`4 < 6`).
* `four_enough`: these readings exist in a real normed space of dimension exactly four, and there
  `a₀, a₁, a₂, z` are linearly independent.  With `OPH.FourReadings.dimension`, four is the least
  dimension of a finite-dimensional real normed space that holds readings of the theorem.

The statement is about the counts as numbers.  Whether the counts of a screen admit such codes is a
separate premise, as in `OPH.InsideOut`.
-/

namespace OPH.FourEnough

open OPH.InsideOut

/-! ## A read count is the largest coordinate difference -/

/-- The largest entry of a code: `top x = max (x 0) (max (x 1) (max (x 2) (x 3)))`. -/
theorem top_eq_max (x : Four) : top x = max (x 0) (max (x 1) (max (x 2) (x 3))) := by
  unfold top up position
  simp only [Fin.succ_zero_eq_one, Fin.succ_one_eq_two]
  rw [← max_add_add_left, ← max_add_add_left, ← max_add_add_left]
  have e3 : ((3 : Fin 4)) = Fin.succ 2 := rfl
  rw [← e3]
  simp only [add_zero, add_sub_cancel]

/-- The smallest entry of a code: `low x = min (x 0) (min (x 1) (min (x 2) (x 3)))`. -/
theorem low_eq_min (x : Four) : low x = min (x 0) (min (x 1) (min (x 2) (x 3))) := by
  unfold low down position
  simp only [Fin.succ_zero_eq_one, Fin.succ_one_eq_two]
  rw [← min_add_add_left, ← min_add_add_left, ← min_add_add_left]
  have e3 : ((3 : Fin 4)) = Fin.succ 2 := rfl
  rw [← e3]
  simp only [add_zero, add_sub_cancel]

/-- Every entry of a code lies between its smallest and its largest entry. -/
theorem low_le_le_top (x : Four) (j : Fin 4) : low x ≤ x j ∧ x j ≤ top x := by
  rw [low_eq_min, top_eq_max]
  fin_cases j <;> simp

/-- The largest entry of a code is one of its entries. -/
theorem exists_eq_top (x : Four) : ∃ j, x j = top x := by
  obtain ⟨j, -, hj⟩ := Finset.exists_max_image Finset.univ x Finset.univ_nonempty
  refine ⟨j, le_antisymm (low_le_le_top x j).2 ?_⟩
  rw [top_eq_max]
  exact max_le (hj 0 (Finset.mem_univ _)) (max_le (hj 1 (Finset.mem_univ _))
    (max_le (hj 2 (Finset.mem_univ _)) (hj 3 (Finset.mem_univ _))))

/-- The smallest entry of a code is one of its entries. -/
theorem exists_eq_low (x : Four) : ∃ j, x j = low x := by
  obtain ⟨j, -, hj⟩ := Finset.exists_min_image Finset.univ x Finset.univ_nonempty
  refine ⟨j, le_antisymm ?_ (low_le_le_top x j).1⟩
  rw [low_eq_min]
  exact le_min (hj 0 (Finset.mem_univ _)) (le_min (hj 1 (Finset.mem_univ _))
    (le_min (hj 2 (Finset.mem_univ _)) (hj 3 (Finset.mem_univ _))))

/-- **A read count is the largest coordinate difference.**  If the count `r` reads `y` on the near
side or on the far side, then `r` is the largest absolute value of the entries of `y`, the norm of
`y` in `Fin 4 → ℝ`. -/
theorem read_norm {side : Bool} {r : ℝ} {y : Four} (h : read side r y) : ‖y‖ = r := by
  obtain ⟨hs, htop, hlow⟩ := h
  have hr : 0 ≤ r := by
    have := (low_le_le_top y 0).1.trans (low_le_le_top y 0).2
    linarith
  apply le_antisymm
  · rw [pi_norm_le_iff_of_nonneg hr]
    intro j
    rw [Real.norm_eq_abs, abs_le]
    exact ⟨hlow.trans (low_le_le_top y j).1, (low_le_le_top y j).2.trans htop⟩
  · cases side with
    | true =>
      obtain ⟨j, hj⟩ := exists_eq_top y
      have hs' : top y = r := hs
      calc r = y j := by rw [hj, hs']
        _ ≤ |y j| := le_abs_self _
        _ = ‖y j‖ := (Real.norm_eq_abs _).symm
        _ ≤ ‖y‖ := norm_le_pi_norm y j
    | false =>
      obtain ⟨j, hj⟩ := exists_eq_low y
      have hs' : low y = -r := hs
      calc r = -y j := by rw [hj, hs', neg_neg]
        _ ≤ |y j| := neg_le_abs _
        _ = ‖y j‖ := (Real.norm_eq_abs _).symm
        _ ≤ ‖y‖ := norm_le_pi_norm y j

/-- **The counts are distances of one normed space.**  If the count `r` of the observer with code
`a` reads the home with code `x`, then `r` is the distance from `a` to `x` in `Fin 4 → ℝ`, the
largest coordinate difference of the two codes. -/
theorem read_dist {side : Bool} {r : ℝ} {x a : Four} (h : read side r (x - a)) : dist x a = r := by
  rw [dist_eq_norm]
  exact read_norm h

/-! ## Readings of `thm:four` in four dimensions -/

/-- A norm in `Fin 4 → ℝ` is fixed by a bound on every entry that one entry attains. -/
theorem norm_eq_of_entries (v : Four) (c : ℝ) (hle : ∀ i, |v i| ≤ c) (j : Fin 4)
    (hj : |v j| = c) : ‖v‖ = c := by
  have hc : 0 ≤ c := hj ▸ abs_nonneg (v j)
  apply le_antisymm
  · rw [pi_norm_le_iff_of_nonneg hc]
    intro i
    rw [Real.norm_eq_abs]
    exact hle i
  · calc c = ‖v j‖ := by rw [Real.norm_eq_abs, hj]
      _ ≤ ‖v‖ := norm_le_pi_norm v j

/-- The first neighbour, `a₀ = (1, -1, 1, 1)`. -/
noncomputable def a₀ : Four := ![1, -1, 1, 1]
/-- The second neighbour, `a₁ = (1, 1, -1, 1)`. -/
noncomputable def a₁ : Four := ![1, 1, -1, 1]
/-- The third neighbour, `a₂ = (1, 1, 1, -1)`. -/
noncomputable def a₂ : Four := ![1, 1, 1, -1]
/-- The far receiver, `z = (4, 2, 2, 2)`. -/
noncomputable def zFar : Four := ![4, 2, 2, 2]
/-- The first further home, `x = (4, 2, 5, 5)`. -/
noncomputable def xHome : Four := ![4, 2, 5, 5]
/-- The second further home, `y = (4, 5, 2, 2)`. -/
noncomputable def yHome : Four := ![4, 5, 2, 2]

/-- **Readings of `thm:four` in `ℝ⁴`.**  With the largest coordinate difference as distance
and the observer at the origin, the codes `a₀, a₁, a₂, z, x, y` satisfy every hypothesis of
Theorem "Four readings": `‖aᵢ‖ = 1`, `‖a₁ - a₂‖ = 2`, `‖z - aᵢ‖ = ‖z‖ - 1 = 3`,
`‖x - a₀‖ = ‖x‖ - 1 = 4`, `‖x - a₁‖ = ‖x - a₂‖ = ‖x‖ + 1 = 6`, `‖y - a₀‖ = ‖y‖ + 1 = 6`,
`‖y - a₁‖ = ‖y - a₂‖ = ‖y‖ - 1 = 4`, and `‖z‖ = 4 < 2 (5 - 3) + (5 - 3) = 6`. -/
theorem readings_in_four : OPH.FourReadings.Readings a₀ a₁ a₂ zFar xHome yHome := by
  have na : ‖a₀‖ = 1 := norm_eq_of_entries _ 1
    (by intro i; fin_cases i <;> norm_num [a₀]) 0 (by norm_num [a₀])
  have nb : ‖a₁‖ = 1 := norm_eq_of_entries _ 1
    (by intro i; fin_cases i <;> norm_num [a₁]) 0 (by norm_num [a₁])
  have nc : ‖a₂‖ = 1 := norm_eq_of_entries _ 1
    (by intro i; fin_cases i <;> norm_num [a₂]) 0 (by norm_num [a₂])
  have nbc : ‖a₁ - a₂‖ = 2 := norm_eq_of_entries _ 2
    (by intro i; fin_cases i <;> norm_num [a₁, a₂]) 2 (by norm_num [a₁, a₂, Matrix.cons_val_two])
  have nz : ‖zFar‖ = 4 := norm_eq_of_entries _ 4
    (by intro i; fin_cases i <;> norm_num [zFar]) 0 (by norm_num [zFar])
  have nx : ‖xHome‖ = 5 := norm_eq_of_entries _ 5
    (by intro i; fin_cases i <;> norm_num [xHome]) 2 (by norm_num [xHome, Matrix.cons_val_two])
  have ny : ‖yHome‖ = 5 := norm_eq_of_entries _ 5
    (by intro i; fin_cases i <;> norm_num [yHome]) 1 (by norm_num [yHome])
  have nza : ‖zFar - a₀‖ = 3 := norm_eq_of_entries _ 3
    (by intro i; fin_cases i <;> norm_num [zFar, a₀]) 0 (by norm_num [zFar, a₀])
  have nzb : ‖zFar - a₁‖ = 3 := norm_eq_of_entries _ 3
    (by intro i; fin_cases i <;> norm_num [zFar, a₁]) 0 (by norm_num [zFar, a₁])
  have nzc : ‖zFar - a₂‖ = 3 := norm_eq_of_entries _ 3
    (by intro i; fin_cases i <;> norm_num [zFar, a₂]) 0 (by norm_num [zFar, a₂])
  have nxa : ‖xHome - a₀‖ = 4 := norm_eq_of_entries _ 4
    (by intro i; fin_cases i <;> norm_num [xHome, a₀]) 2
    (by norm_num [xHome, a₀, Matrix.cons_val_two])
  have nxb : ‖xHome - a₁‖ = 6 := norm_eq_of_entries _ 6
    (by intro i; fin_cases i <;> norm_num [xHome, a₁]) 2
    (by norm_num [xHome, a₁, Matrix.cons_val_two])
  have nxc : ‖xHome - a₂‖ = 6 := norm_eq_of_entries _ 6
    (by intro i; fin_cases i <;> norm_num [xHome, a₂]) 3
    (by norm_num [xHome, a₂, Matrix.cons_val_three])
  have nya : ‖yHome - a₀‖ = 6 := norm_eq_of_entries _ 6
    (by intro i; fin_cases i <;> norm_num [yHome, a₀]) 1 (by norm_num [yHome, a₀])
  have nyb : ‖yHome - a₁‖ = 4 := norm_eq_of_entries _ 4
    (by intro i; fin_cases i <;> norm_num [yHome, a₁]) 1 (by norm_num [yHome, a₁])
  have nyc : ‖yHome - a₂‖ = 4 := norm_eq_of_entries _ 4
    (by intro i; fin_cases i <;> norm_num [yHome, a₂]) 1 (by norm_num [yHome, a₂])
  have nxz : ‖xHome - zFar‖ = 3 := norm_eq_of_entries _ 3
    (by intro i; fin_cases i <;> norm_num [xHome, zFar]) 2
    (by norm_num [xHome, zFar, Matrix.cons_val_two])
  have nyz : ‖yHome - zFar‖ = 3 := norm_eq_of_entries _ 3
    (by intro i; fin_cases i <;> norm_num [yHome, zFar]) 1 (by norm_num [yHome, zFar])
  refine ⟨na, nb, nc, nbc, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · rw [nza, nz]; norm_num
  · rw [nzb, nz]; norm_num
  · rw [nzc, nz]; norm_num
  · rw [nxa, nx]; norm_num
  · rw [nxb, nx]; norm_num
  · rw [nxc, nx]; norm_num
  · rw [nya, ny]; norm_num
  · rw [nyb, ny]; norm_num
  · rw [nyc, ny]; norm_num
  · rw [nz, nx, nxz, ny, nyz]; norm_num

/-- **Four are enough.**  Readings of Theorem "Four readings" exist in a real normed space of
dimension exactly four, `ℝ⁴` with the largest coordinate difference as distance, and there the three
neighbours and the far receiver are linearly independent.  By `OPH.FourReadings.dimension` no
finite-dimensional real normed space of smaller dimension holds such readings. -/
theorem four_enough :
    OPH.FourReadings.Readings a₀ a₁ a₂ zFar xHome yHome
      ∧ LinearIndependent ℝ ![a₀, a₁, a₂, zFar]
      ∧ Module.finrank ℝ Four = 4 := by
  refine ⟨readings_in_four, OPH.FourReadings.fourIndependent readings_in_four, ?_⟩
  simp [Four]

end OPH.FourEnough

assert_no_sorry OPH.FourEnough.read_norm
assert_no_sorry OPH.FourEnough.read_dist
assert_no_sorry OPH.FourEnough.readings_in_four
assert_no_sorry OPH.FourEnough.four_enough

#print axioms OPH.FourEnough.read_norm
#print axioms OPH.FourEnough.read_dist
#print axioms OPH.FourEnough.readings_in_four
#print axioms OPH.FourEnough.four_enough
