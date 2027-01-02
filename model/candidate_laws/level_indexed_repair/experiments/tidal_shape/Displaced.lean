import Std

/-! Finite algebra for equal-radius displaced balls. The geometric and
entropy integrals, the independent area exchange rate and the static
release law are inputs. All readings use the same length convention. -/

open Lean.Grind
namespace OPH.Displaced

variable {K : Type} [CommRing K]

/-- Equal backgrounds cancel. Averaging opposite displacements also
cancels an unknown signed first moment of the enclosed source. -/
theorem opposite (center plus minus common dipole L total : K)
    (hc : center = common)
    (hp : plus = common - L*total + dipole)
    (hm : minus = common - L*total - dipole) :
    (center - plus) + (center - minus) = 2*L*total := by
  grind

/-- Carry signed errors in area loss D, entropy balance and the matter
first law separately. M is the exterior mass parameter in length units. -/
theorem residual (D s M E η ħ π L : K) :
    2*π*L*(4*η*ħ*M - E) =
      η*ħ*(8*π*L*M - D) + ħ*(η*D - s) + (s*ħ - 2*π*L*E) := by
  grind

/-- Inward accelerations measured on the two released probes' own clocks.
The homogeneous coefficient may have either sign. -/
theorem release (R S a b M h : K)
    (ha : R^2*a = M - h*R^3) (hb : S^2*b = M - h*S^3) :
    R^2*S^2*(S*a - R*b) = (S^3 - R^3)*M := by
  grind

/-- At R, 2R and 3R, f is the inner radial factor squared, e = M/R,
h is the homogeneous term times R² and u,v are squared pulse ratios.
The same u,v can be read from the scaled sine ratios of a light ray. -/
theorem optical (f e h u v : K)
    (inner : f = 1 - 2*e - h)
    (middle : f*u = 1 - e - 4*h)
    (outer : 3*f*v = 3 - 2*e - 27*h) :
    f*(8*(u - 1) - 3*(v - 1)) = 4*e := by
  grind

variable [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K] [OrderedRing K]

/-- A nonzero displacement with positive weight fixes the same energy
scale without choosing a homogeneous curvature. -/
theorem calibration (D s M E η ħ π L : K)
    (pos : 0 < 2*π*L)
    (area : D = 8*π*L*M)
    (matter : s*ħ = 2*π*L*E)
    (balance : s = η*D) :
    4*η*ħ*M = E := by
  have zero : 2*π*L*(4*η*ħ*M - E) = 0 := by
    rw [residual D s M E η ħ π L]
    grind
  by_cases hi : E < 4*η*ħ*M
  · have := OrderedRing.mul_pos pos (show 0 < 4*η*ħ*M - E by grind)
    grind
  by_cases lo : 4*η*ħ*M < E
  · have := OrderedRing.mul_pos pos (show 0 < E - 4*η*ħ*M by grind)
    grind
  grind

/-- A pair of withheld release readings must give the source energy
for any common homogeneous term. No division by a radius difference. -/
theorem predict (D s M E η ħ π L R S a b h : K)
    (pos : 0 < 2*π*L)
    (area : D = 8*π*L*M)
    (matter : s*ħ = 2*π*L*E)
    (balance : s = η*D)
    (ha : R^2*a = M - h*R^3) (hb : S^2*b = M - h*S^3) :
    4*η*ħ*(R^2*S^2*(S*a - R*b)) = (S^3 - R^3)*E := by
  rw [release R S a b M h ha hb, ← calibration D s M E η ħ π L pos area matter balance]
  grind

#print axioms opposite
#print axioms residual
#print axioms release
#print axioms optical
#print axioms calibration
#print axioms predict

end OPH.Displaced
