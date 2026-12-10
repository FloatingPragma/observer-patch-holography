/-!
A cap is a Boolean label on the faces of a closed chart. Each seam names its
two incident faces. The rim reader can use all seam names and time histories.
-/
namespace OPH.CapRim

variable {Face Seam Records Area : Type}

def rim (left right : Seam → Face) (inside : Face → Bool) (j : Seam) : Bool :=
  xor (inside (left j)) (inside (right j))

theorem complement_rim (left right : Seam → Face) (inside : Face → Bool) :
    rim left right (fun f => !(inside f)) = rim left right inside := by
  funext j
  change xor (!(inside (left j))) (!(inside (right j))) = xor (inside (left j)) (inside (right j))
  cases inside (left j) <;> cases inside (right j) <;> rfl

/-- Any experiment whose sole cap-dependent input is the set of rim transponders
produces the same record on the complement. This includes finite thresholds,
asymmetric travel, missing echoes and randomized instruments at a fixed draw. -/
theorem complement_records (left right : Seam → Face) (inside : Face → Bool)
    (read : (Seam → Bool) → Records) :
    read (rim left right (fun f => !(inside f))) = read (rim left right inside) :=
  congrArg read (complement_rim left right inside)

/-- Two different area labels on that pair preclude any exact decoder of the
labels from these records. The domain must include both sides. -/
theorem no_area_decoder (left right : Seam → Face) (inside : Face → Bool)
    (read : (Seam → Bool) → Records) (outer inner : Area) (different : outer ≠ inner) :
    ¬ ∃ decode : Records → Area,
      decode (read (rim left right (fun f => !(inside f)))) = outer ∧
      decode (read (rim left right inside)) = inner := by
  rintro ⟨decode, hOuter, hInner⟩
  rw [complement_records left right inside read] at hOuter
  exact different (hOuter.symm.trans hInner)

end OPH.CapRim
