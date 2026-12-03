import Mathlib

namespace ReciprocalSeam.ClosedCut

variable {V : Type*}

def indicator (region : V → Bool) (a : V) : ℤ :=
  if region a then 1 else 0

def incidence (region : V → Bool) (a b : V) : ℤ :=
  indicator region a - indicator region b

/-- Transfers wholly inside or wholly outside the cut have no net effect. -/
theorem quiet_edge (region : V → Bool) (a b : V) (h : region a = region b) :
    incidence region a b = 0 := by
  simp [incidence, indicator, h]

/-- A positive amount J deposited at b is withdrawn from a. The same
signed shift in the oriented a-to-b flux preserves the regional balance. -/
theorem conserved_step (region : V → Bool) (a b : V) (J flux charge : ℤ)
    (h : flux = charge) :
    flux - J * incidence region a b =
      charge + ((-J) * indicator region a + J * indicator region b) := by
  rw [h]
  unfold incidence
  ring

theorem signed_face_telescope (region : V → Bool) (corners : List V) (first : V) :
    (corners.foldl (fun (st : V × ℤ) b => (b, st.2 + incidence region st.1 b))
      (first, 0)).2 + incidence region
        (corners.foldl (fun (st : V × ℤ) b => (b, st.2 + incidence region st.1 b))
          (first, 0)).1 first = 0 := by
  have go : ∀ (xs : List V) (a : V) (s : ℤ),
      let st := xs.foldl (fun (st : V × ℤ) b => (b, st.2 + incidence region st.1 b)) (a, s)
      st.2 + incidence region st.1 first = s + incidence region a first := by
    intro xs
    induction xs with
    | nil =>
        intro a s
        rfl
    | cons b xs ih =>
        intro a s
        simp only [List.foldl_cons]
        rw [ih]
        unfold incidence
        ring
  simpa [incidence] using go corners first 0

/-- Once balance holds for both regions, the measured flux agrees whenever
the two enclosed charge sums agree. No flux labels are compared pointwise. -/
theorem deformation (f1 f2 q1 q2 : ℤ) (h1 : f1 = q1) (h2 : f2 = q2) (eq : q1 = q2) :
    f1 = f2 := h1.trans (eq.trans h2.symm)

end ReciprocalSeam.ClosedCut
