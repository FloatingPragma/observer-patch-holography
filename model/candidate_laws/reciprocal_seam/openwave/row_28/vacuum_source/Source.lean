import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.VacuumSource

noncomputable def normal (z p q l m d x y : ℝ) :=
  z + 2*l*x + 2*m*y + p*x^2 + 2*d*x*y + q*y^2

/-- Opposite cross terms cancel and the two diagonal entries get equal weight. -/
theorem three (z p q l m d s : ℝ) (hs : s^2 = 3) :
    (normal z p q l m d 1 0 +
     normal z p q l m d (-1/2) (s/2) +
     normal z p q l m d (-1/2) (-s/2))/3 = z + (p+q)/2 := by
  unfold normal
  ring_nf
  rw [hs]
  ring

/-- The same directions read the determinant of either shape operator. -/
theorem shape_from_three (a d c s u v w : ℝ) (hs : s^2 = 3)
    (hu : u = a) (hv : v = (a+3*d-2*s*c)/4) (hw : w = (a+3*d+2*s*c)/4) :
    ((u+v+w)^2 - 2*(u^2+v^2+w^2))/3 = a*d - c^2 := by
  rw [hu,hv,hw]
  ring_nf
  rw [hs]
  ring

/-- X,P,Q are the 12,13,23 spacelike components and Z the 03 component.
Only two component identities are needed. -/
theorem local_read {X P Q Z intrinsic shape beam : ℝ}
    {Λ κ ρ T1 T2 T3 : ℝ}
    (time : X+P+Q = Λ+κ*ρ)
    (space : P+Q-Z = Λ+κ*(ρ-T1-T2+T3)/2)
    (gauss : intrinsic = X+shape)
    (rays : beam = Z+(P+Q)/2) :
    Λ = 3*intrinsic - 3*shape + 2*beam - κ*(2*ρ+T1+T2-T3) := by
  linarith only [time,space,gauss,rays]

/-- Curvature and response entries are integrals on the same cells.
A common constant Λ multiplies each cell area. -/
structure Cell where
  area : ℝ
  angle : ℝ
  shape : ℝ
  beam : ℝ
  matter : ℝ

def total (f : Cell → ℝ) : List Cell → ℝ
  | [] => 0
  | c :: cs => f c + total f cs

theorem integrated (Λ : ℝ) (cs : List Cell)
    (reading : ∀ c ∈ cs, Λ*c.area =
      3*c.angle - 3*c.shape + 2*c.beam - c.matter) :
    Λ * total Cell.area cs = 3 * total Cell.angle cs - 3 * total Cell.shape cs +
      2 * total Cell.beam cs - total Cell.matter cs := by
  induction cs with
  | nil => simp [total]
  | cons c cs ih =>
    have one := reading c (List.mem_cons_self)
    have rest := ih (fun d hd => reading d (List.mem_cons_of_mem _ hd))
    simp only [total, mul_add]
    linarith only [one, rest]

theorem target {Λ π : ℝ} (cs : List Cell)
    (reading : ∀ c ∈ cs, Λ*c.area =
      3*c.angle - 3*c.shape + 2*c.beam - c.matter)
    (sphere : total Cell.angle cs = 4*π) :
    Λ * total Cell.area cs = 12*π ↔
      2*total Cell.beam cs = 3*total Cell.shape cs + total Cell.matter cs := by
  have h := integrated Λ cs reading
  constructor <;> intro eq <;> linarith only [h, sphere, eq]

assert_no_sorry three
assert_no_sorry shape_from_three
assert_no_sorry local_read
assert_no_sorry integrated
assert_no_sorry target
end ReciprocalSeam.VacuumSource
