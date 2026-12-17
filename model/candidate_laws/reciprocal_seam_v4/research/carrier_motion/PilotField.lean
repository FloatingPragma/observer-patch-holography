import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Algebra.Module.LinearMap.Defs
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Signed contrasts at the ends of an exchange tree. The launch, noise,
minimal terminal set and the stationary equations are physical inputs.
The three coordinates use the type of OPH.C1Lorentz.Spatial. -/

namespace ReciprocalSeamV4.PilotField

open Matrix

noncomputable section

/-- The two input phases interfere with the undisturbed colour. -/
theorem readSigns (b p x y : ℝ) (hp : p ≠ 0) :
    let a := b - p*y
    let c := b + p*y
    let d := b - p*x
    let e := b + p*x
    (e-d)/(2*p) = x ∧ (c-a)/(2*p) = y := by
  have h : 2*p ≠ 0 := mul_ne_zero (by norm_num) hp
  dsimp only
  constructor <;> apply (div_eq_iff h).2 <;> ring

/-- A real current across a cut fixes the imaginary drop. -/
theorem edge (x y a b j : ℝ)
    (first : (x-y-(a-b))/2 = j)
    (second : (x-y+(a-b))/2 = 0) :
    b-a = j ∧ x-y = j ∧ x-j/2 = y+j/2 := by
  constructor
  · linarith
  constructor <;> linarith

/-- Eliminating the interior gives the balanced source seen at the
exit detectors. The outgoing boundary value differs by the injected
boundary current, which is real for the measured differences. -/
theorem eliminate {E I : Type*} [AddCommGroup E] [Module ℝ E]
    [AddCommGroup I] [Module ℝ I]
    (A : E →ₗ[ℝ] E) (B : I →ₗ[ℝ] E) (C : E →ₗ[ℝ] I)
    (D K : I →ₗ[ℝ] I) (inv : ∀ z, K (z - D z) = z)
    (x j : E) (y k : I)
    (outside : x - (A x + B y) = j)
    (inside : y - D y = C x + k) :
    (x-j) - (A (x-j) + B (K (C (x-j)))) = A j + B (K (C j + k)) := by
  have hy : K (C x + k) = y := by rw [← inside, inv]
  have hx : x-j = A x + B y := by rw [← outside]; abel
  have hy' : y = K (C x) + K k := by rw [← map_add, hy]
  rw [map_sub, map_sub, map_sub, map_sub, map_add K, map_add B, hx, hy', map_add B]
  abel

/-- Quantitative uniqueness on the quarter grid. A differing comparison
has norm at least one quarter. Both fits in the same error ball give the
second inequality after shifting the 32 rows. -/
theorem uniqueRepeat (d e : ℝ) (grid : d = 0 ∨ 1/4 ≤ d)
    (small : e ≤ 22/1000) (obs : (2/5)*d ≤ 4*e) : d = 0 := by
  rcases grid with h | h
  · exact h
  · linarith

/-- Error after the inverse on the zero sum subspace. -/
theorem stableTotal (d err : ℝ)
    (perturb : (1 - (32/10)*(106/10000))*d ≤
      (32/10)*(106/10000)*(1415/1000+34/10))
    (contrast : err ≤ (1415/1000)*d) : err < 1/4 := by
  linarith

abbrev Response := Fin 4 → ℝ
abbrev Spatial := Fin 3 → ℝ

/-- The comparison A,F,E,G is centred before taking these three signs. -/
def axes (v : Response) : Spatial :=
  ![(v 0+v 1-v 2-v 3)/2,(v 0-v 1+v 2-v 3)/2,(v 0-v 1-v 2+v 3)/2]

def total (v : Response) : ℝ := v 0 + v 1 + v 2 + v 3

theorem restDot (x y : Response) (hx : total x = 0) :
    (∑ i, axes x i * axes y i) = ∑ j, x j * y j := by
  have h : total x * total y = 0 := by rw [hx, zero_mul]
  rw [Fin.sum_univ_three, Fin.sum_univ_four]
  change (x 0+x 1-x 2-x 3)/2*((y 0+y 1-y 2-y 3)/2) +
    (x 0-x 1+x 2-x 3)/2*((y 0-y 1+y 2-y 3)/2) +
    (x 0-x 1-x 2+x 3)/2*((y 0-y 1-y 2+y 3)/2) = _
  unfold total at h
  linarith

/-- Three independent changes of position from four measured ends. -/
theorem volume :
    Matrix.det (!![2,1,1; 1,10,9; 1,9,10] :
      Matrix (Fin 3) (Fin 3) ℝ) = 36 := by
  have h (a b c d : ℝ) :
      Matrix.det (!![a,b,b; b,c,d; b,d,c] : Matrix (Fin 3) (Fin 3) ℝ) =
        a*c*c - a*d*d - b*b*c + b*d*b + b*b*d - b*c*b := by
    rw [Matrix.det_fin_three]
    rfl
  rw [h]
  norm_num

theorem noPlane (x y : Fin 3 → Fin 2 → ℝ) :
    (Matrix.of fun i j => x i 0 * y j 0 + x i 1 * y j 1) ≠
      (!![2,1,1; 1,10,9; 1,9,10] : Matrix (Fin 3) (Fin 3) ℝ) := by
  intro h
  have proof := volume
  rw [← h, Matrix.det_fin_three] at proof
  simp only [Matrix.of_apply] at proof
  linarith

/-- For a circulation measurement the two equal symmetric durations
cancel. A clock origin contributes the same gradient on each leg. -/
theorem circuit (a b c x y z i j k : ℝ) :
    let forward := (a+x+i-j)+(b+y+j-k)+(c+z+k-i)
    let backward := (c-z+i-k)+(b-y+k-j)+(a-x+j-i)
    forward - backward = 2*(x+y+z) := by
  dsimp only
  ring

/-- The optical cosine bound 3/10 excludes the measured squared
cosine 1/20, conditional on that identification of direction. -/
theorem incompatible (c : ℝ) (angle : 20*c^2 = 1) (light : 3/10 ≤ c) : False := by
  nlinarith

/-- A scalar coordinate common to the carrier port comparison and
the response of the four ends. The paired port labels are equal.
At B and C the signed response is harmonic. -/
theorem commonAxis (a b c d e f g : ℝ)
    (ab : b-a = d-c) (bc : c-b = e-d) (bf : f-b = g-d)
    (middle : b+d = 2*c) (left : a+c+f = 3*b) :
    let s := b-a
    c = a+2*s ∧ d = a+3*s ∧ e = a+4*s ∧ f = a+s ∧ g = a+3*s := by
  dsimp only
  constructor
  · linarith
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

/-- Spatial rank of the three displacements AB, BC, DE in one
monitored run, in quarter units. CD repeats BC. -/
theorem track :
    Matrix.det (!![12,8,4; 8,16,8; 4,8,12] :
      Matrix (Fin 3) (Fin 3) ℝ) = 16^3/4 := by
  have h (a b c d : ℝ) :
      Matrix.det (!![a,b,c; b,d,b; c,b,a] : Matrix (Fin 3) (Fin 3) ℝ) =
        a*d*a - a*b*b - b*b*a + b*b*c + c*b*b - c*d*c := by
    rw [Matrix.det_fin_three]
    rfl
  rw [h]
  norm_num

/-- On the observer's own clock take round trips of length T, 2T, 3T.
Write u for the squared fractional first radius. Eliminate u between
the doubling, tripling and stationary clock laws. -/
theorem threeSurveys (s u t q : ℝ) (double : s*(1+u)=2)
    (triple : t*(1+3*u)=3+u) (clock : q=1-u) :
    s*u=2-s ∧ (3-s)*t=1+s ∧ s*q=2*(s-1) := by
  have d : s*u=2-s := by linarith
  have step : s*(1+3*u)=2*(3-s) := by linarith
  have step' : s*(3+u)=2*(1+s) := by linarith
  refine ⟨d, ?_, ?_⟩
  · have aux := congrArg (fun x : ℝ => s*x) triple
    dsimp only at aux
    rw [step', mul_left_comm, step] at aux
    linarith
  · rw [clock]
    linarith

/-- Shell area proportional to the number of equal intervals fails
the third radius test, even if the horizon radius was not given. -/
theorem linearAreaFails (s t : ℝ) (a : s^2=2) (b : t^2=3)
    (pred : (3-s)*t=1+s) : False := by
  have h := congrArg (fun x : ℝ => x^2) pred
  dsimp only at h
  rw [mul_pow, b] at h
  have c : s=3/2 := by linarith
  rw [c] at a
  norm_num at a

assert_no_sorry readSigns
assert_no_sorry edge
assert_no_sorry eliminate
assert_no_sorry uniqueRepeat
assert_no_sorry stableTotal
assert_no_sorry restDot
assert_no_sorry volume
assert_no_sorry noPlane
assert_no_sorry circuit
assert_no_sorry incompatible
assert_no_sorry commonAxis
assert_no_sorry track
assert_no_sorry threeSurveys
assert_no_sorry linearAreaFails

end
end ReciprocalSeamV4.PilotField
