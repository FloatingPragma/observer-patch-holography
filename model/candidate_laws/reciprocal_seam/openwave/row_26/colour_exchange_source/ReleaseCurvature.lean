import Lean

/-!
Blue-position readout at a sharp launch on a finite weighted exchange graph.
The real and imaginary coordinates below work over any commutative ring.
For quantum amplitudes take the coordinates in the real numbers. A vector
index includes every unobserved stock and reference label.
-/
namespace ReciprocalSeam.ReleaseCurvature

variable {R : Type} [Lean.Grind.CommRing R]

abbrev Amplitudes (R : Type) := List (R × R)

def mass : Amplitudes R → R
  | [] => 0
  | (x, y) :: v => x*x + y*y + mass v

/-- First derivative of a zero-opening exterior amplitude when the
Hamiltonian block is minus h times a norm-preserving exchange. -/
def outgoing (h : R) (z : R × R) : R × R := (-h*z.2, h*z.1)

/-- The arbitrary second-order amplitude at an empty detector contributes
first at cubic order to its probability. This is a polynomial identity. -/
theorem empty_detector_remainder (t x y u v : R) :
    (t*x+t*t*u)^2 + (t*y+t*t*v)^2 =
    t^2*(x^2+y^2) + t^3*(2*(x*u+y*v)+t*(u^2+v^2)) := by
  grind

theorem mass_outgoing (h : R) (v : Amplitudes R) :
    mass (v.map (outgoing h)) = h*h*mass v := by
  induction v with
  | nil => simp only [List.map_nil, mass]; grind
  | cons z v ih =>
    rcases z with ⟨x, y⟩
    simp only [List.map_cons, outgoing, mass] at *
    grind

/-- One block out of the launch site. The half-rate is a/2 for bond
strength a. A zero half-rate includes a destination with no launch contact. -/
structure Exit (R : Type) [Lean.Grind.CommRing R] where
  halfRate : R
  score : R
  exchange : Amplitudes R → Amplitudes R
  preserves : ∀ v, mass (exchange v) = mass v

def exitCoeff (e : Exit R) (v : Amplitudes R) : R :=
  mass ((e.exchange v).map (outgoing e.halfRate))

theorem exit_probability_coefficient (e : Exit R) (v : Amplitudes R)
    (normalized : mass v = 1) :
    exitCoeff e v = e.halfRate^2 := by
  rw [exitCoeff, mass_outgoing, e.preserves, normalized]
  grind

def total {α : Type} (f : α → R) : List α → R
  | [] => 0
  | x :: xs => f x + total f xs

/-- From unit total probability, the launch detector has the negative
of the summed exterior quadratic coefficients. Its own Hamiltonian block
can mix the other labels arbitrarily. -/
def scoreCurvature (openingScore : R) (es : List (Exit R)) (v : Amplitudes R) : R :=
  2 * (total (fun e => e.score * exitCoeff e v) es -
       openingScore * total (fun e => exitCoeff e v) es)

theorem weighted_coefficient (d : R) (es : List (Exit R)) (v : Amplitudes R)
    (normalized : mass v = 1) :
    total (fun e => e.score * exitCoeff e v) es - d * total (fun e => exitCoeff e v) es =
    total (fun e => e.halfRate^2 * (e.score-d)) es := by
  induction es with
  | nil => simp only [total]; grind
  | cons e es ih =>
    simp only [total, exit_probability_coefficient e v normalized]
    grind

/-- Twice the score's release curvature equals the sum of the squared
full rates times the respective changes in detector score. -/
theorem full_rate_curvature (d : R) (es : List (Exit R)) (v : Amplitudes R)
    (normalized : mass v = 1) :
    2 * scoreCurvature d es v =
    total (fun e => (2*e.halfRate)^2 * (e.score-d)) es := by
  rw [scoreCurvature, weighted_coefficient d es v normalized]
  induction es with
  | nil => simp only [total]; grind
  | cons e es ih => simp only [total]; grind

/-- Assemble the outcome records without prescribing a value to the home
detector's quadratic coefficient. Conservation of total probability fixes
it once the outgoing coefficients have been calculated. -/
theorem conserved_readout_curvature (d homeCoeff : R) (es : List (Exit R))
    (v : Amplitudes R) (normalized : mass v = 1)
    (conserved : homeCoeff + total (fun e => exitCoeff e v) es = 0) :
    2 * (2 * (d*homeCoeff + total (fun e => e.score * exitCoeff e v) es)) =
    total (fun e => (2*e.halfRate)^2 * (e.score-d)) es := by
  have h := full_rate_curvature d es v normalized
  unfold scoreCurvature at h
  grind

theorem source_independent (d : R) (es : List (Exit R)) (v w : Amplitudes R)
    (hv : mass v = 1) (hw : mass w = 1) :
    scoreCurvature d es v = scoreCurvature d es w := by
  unfold scoreCurvature
  rw [weighted_coefficient d es v hv, weighted_coefficient d es w hw]

end ReciprocalSeam.ReleaseCurvature
