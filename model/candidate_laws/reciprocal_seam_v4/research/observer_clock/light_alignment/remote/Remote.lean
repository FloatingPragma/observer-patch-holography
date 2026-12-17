import Init

/-!
Scalar identities used by the remote voltage and charge response.
Inner products below are real. The oscillator, spectral gap and
stationary preparation assumptions are specified in the experiment.
-/

namespace ReciprocalSeam.Guide.Remote
open Lean.Grind

section
variable {F V : Type} [CommRing F]

/-- Opposite held probes cancel their own price, including a common contribution. -/
theorem voltage (field probe same : F) :
    (field+probe)^2 + same - ((field-probe)^2+same) = 4*field*probe := by grind

/-- The measured covariance of the two bits is the determinant of their table. -/
theorem connected (a b c d : F) (total : a+b+c+d = 1) :
    a-b-c+d - (a+b-c-d)*(a-b+c-d) = 4*(a*d-b*c) := by
  have h : (a-b-c+d)*(a+b+c+d) = a-b-c+d := by rw [total]; grind
  grind

/-- The adjoint column u tests the residual on the fluctuation of the
requested sign. T is H-E, y is the trial, w is the error orthogonal
to y, and the exact ray is c y + w. -/
theorem dual (dot : V → V → F) (T : V → V)
    (u w y target : V) (defect residual c loss : F)
    (sym : ∀ a b, dot a (T b) = dot (T a) b)
    (test : dot w (T u) = dot w target + defect)
    (ray : dot (T w) u = -loss * dot w u - c * residual)
    (flip : dot u (T w) = dot (T w) u)
    (orthogonal : dot u y = 0)
    (apply : residual = dot u (T y)) :
    dot w target = -loss * dot w u - c * dot (T u) y - defect ∧
    dot u y + dot u (T w) = dot w target + defect := by
  have h := sym w u
  have k := sym u y
  grind

/-- Mixed diagonal and one-quantum excursions reduce to one frequency weight.
Here t is the mode frequency, d the exchange gap. Multiply the second-order
covariance coefficient by eight and clear d*(d+t)^2. -/
theorem kernel (d t : F) :
    -t*(d+t)^2 + t^2*(d+t) + d*t^2 = -t*d^2 := by grind

/-- Triple phase prediction with the sine of the input angle. -/
theorem triple (s c : F) (unit : s^2+c^2 = 1) :
    s*(c^2-s^2) + c*(2*s*c) = (3-4*s^2)*s := by
  have h : s*(s^2+c^2) = s := by rw [unit]; grind
  grind

end
end ReciprocalSeam.Guide.Remote
