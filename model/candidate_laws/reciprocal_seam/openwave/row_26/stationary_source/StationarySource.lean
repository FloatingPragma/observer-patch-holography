import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.StationarySource

variable {E B : Type*} [AddCommGroup E] [Module ℚ E] [AddCommGroup B] [Module ℚ B]

/-- The existing staggered field update. -/
def update (curl : E →ₗ[ℚ] B) (boundary : B →ₗ[ℚ] E) (h : ℚ)
    (e : E) (b : B) : E × B :=
  let b' := b - h • curl e
  (e + h • boundary b', b')

/-- A field contrast in the curl kernel stays intact through any step length. -/
theorem shift_persists (curl : E →ₗ[ℚ] B) (boundary : B →ₗ[ℚ] E) (h : ℚ)
    (e d : E) (b : B) (silent : curl d = 0) :
    update curl boundary h (e+d) b =
      ((update curl boundary h e b).1+d, (update curl boundary h e b).2) := by
  simp [update, map_add, silent, add_right_comm]

/-- Signed source reversals remove the reference cross term in the quadratic work. -/
theorem switch_work (reference shift : ℚ) :
    ((reference+shift)^2+(reference-shift)^2)/4-reference^2/2 = shift^2/2 := by ring

/-- Curl-generated changes have zero score on a stationary direction.
The remaining contribution from each sharp charge transfer is an integer. -/
theorem admitted_score {X Y : Type*}
    [AddCommGroup X] [Module ℚ X] [AddCommGroup Y] [Module ℚ Y]
    (score : X →ₗ[ℚ] ℚ) (writeFace : Y →ₗ[ℚ] X)
    (closed : ∀ y, score (writeFace y) = 0)
    (field charge : X) (y : Y) (a b : ℤ)
    (before : score field = a) (transfer : score charge = b) :
    score (field + charge + writeFace y) = ((a + b : ℤ) : ℚ) := by
  simp [map_add, closed, before, transfer]

/-- A static weak-field mass normalization with positive coupling puts
a nonzero difference between the two exterior proper-clock averages. -/
theorem measurable_shell_difference {near far G work : ℝ} (nearPos : 0 < near)
    (outside : near < far) (Gpos : 0 < G) (workPos : 0 < work) :
    0 < G * work * (1/near - 1/far) := by
  have farPos := nearPos.trans outside
  have diff := (one_div_lt_one_div_of_lt nearPos outside)
  exact mul_pos (mul_pos Gpos workPos) (sub_pos.mpr diff)

/-- Each command can use the entire observed history, including a common
random seed fixed in the policy. -/
def transcript {S R Cmd : Type*} (read : S → R) (step : S → Cmd → S)
    (policy : List R → Cmd) : ℕ → List R → S → List R
  | 0, _, _ => []
  | n+1, history, s =>
    let seen := read s
    let history' := history ++ [seen]
    seen :: transcript read step policy n history' (step s (policy history'))

/-- If matched preparations keep the same outside records after every
allowed command, feedback based on those records cannot distinguish them. -/
theorem adaptive_exterior {S R Cmd : Type*} (read : S → R) (step : S → Cmd → S)
    (policy : List R → Cmd) (paired : S → S → Prop)
    (seen : ∀ {a b}, paired a b → read a = read b)
    (preserved : ∀ {a b} c, paired a b → paired (step a c) (step b c))
    (n : ℕ) (history : List R) (a b : S) (start : paired a b) :
    transcript read step policy n history a = transcript read step policy n history b := by
  induction n generalizing history a b with
  | zero => rfl
  | succ n ih =>
    simp only [transcript, seen start]
    exact congrArg (List.cons (read b)) (ih _ _ _ (preserved _ start))

assert_no_sorry shift_persists
assert_no_sorry switch_work
assert_no_sorry admitted_score
assert_no_sorry measurable_shell_difference
assert_no_sorry adaptive_exterior
end OPH.ReciprocalSeam.StationarySource
