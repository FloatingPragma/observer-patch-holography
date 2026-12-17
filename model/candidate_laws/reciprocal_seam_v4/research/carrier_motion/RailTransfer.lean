import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Field.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailTransfer
variable {ι K : Type} [Fintype ι] [Field K]

def step (U : ι → ι → K) (v : ι → K) (i : ι) := ∑ j, U i j * v j

/-- The unmodified and the challenged colour readouts eliminate the
unknown phase of the final amplitude, row by row. -/
def consistent (V : ι → ι → K) (S p k z : ι → K) : Prop :=
  ∀ i, p i * step V (fun j => S j * z j) i = k i * step V z i

theorem comparison (V : ι → ι → K) (S z reference p k : ι → K)
    (blank : ∀ i, p i = reference i * step V z i)
    (signal : ∀ i, k i = reference i * step V (fun j => S j * z j) i) :
    consistent V S p k z := by
  intro i
  rw [blank i, signal i]
  ring

/-- A one-dimensional solution space fixes every matrix element in
the common site convention up to the same scalar. The known middle
amplitudes are positive, hence nonzero. -/
theorem identify (V : ι → ι → K) (S p k b z y : ι → K)
    (support : ∀ i, b i ≠ 0)
    (unique : ∀ v w, consistent V S p k v → consistent V S p k w →
      (∃ i, w i ≠ 0) → ∃ c, ∀ i, v i = c * w i)
    (hz : consistent V S p k z) (hy : consistent V S p k y)
    (nz : ∃ i, z i ≠ 0) (ny : ∃ i, y i ≠ 0) :
    ∃ c, c ≠ 0 ∧ ∀ i j, (z i / b i) * V i j = c * ((y i / b i) * V i j) := by
  obtain ⟨c, h⟩ := unique z y hz hy ny
  refine ⟨c, ?_, ?_⟩
  · obtain ⟨i, hi⟩ := nz
    intro hc
    apply hi
    rw [h i, hc, zero_mul]
  · intro i j
    have recovered : z i / b i * b i = c * y i := by
      rw [div_mul_cancel₀ _ (support i), h i]
    apply mul_right_cancel₀ (support i)
    calc
      _ = (z i / b i * b i) * V i j := by ring
      _ = c * (y i / b i * b i) * V i j := by rw [recovered, div_mul_cancel₀ _ (support i)]
      _ = _ := by ring

def program (U : ι → ι → K) (v : ι → K) : List (ι → K) → ι → K
  | [] => v
  | f :: fs => fun i => f i * step U (program U v fs) i

/-- Each word of position filters, including a resolved path with
measurements, transforms by an input basis change and a common phase. -/
theorem transport (U V : ι → ι → K) (d v : ι → K) (c : K)
    (h : ∀ i j, V i j * d j = c * d i * U i j)
    (fs : List (ι → K)) (i : ι) :
    program V (fun j => d j * v j) fs i =
      c ^ fs.length * d i * program U v fs i := by
  induction fs generalizing i with
  | nil => simp [program]
  | cons f fs ih =>
    have hm : step V (program V (fun j => d j * v j) fs) i =
        c ^ (fs.length + 1) * d i * step U (program U v fs) i := by
      unfold step
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro j _
      rw [ih j, pow_succ]
      calc
        _ = (V i j * d j) * c ^ fs.length * program U v fs j := by ring
        _ = _ := by rw [h i j]; ring
    simp only [program, List.length_cons, hm]
    ring

/-- The product round a closed ordered triangle cancels the three
amplitude factors. This identity uses no reset. -/
theorem triangle (a b c x y z u v w : K) :
    (y * u * a) * (z * v * b) * (x * w * c) =
      (x * a) * (y * b) * (z * c) * (u * v * w) := by ring

assert_no_sorry comparison
assert_no_sorry identify
assert_no_sorry transport
assert_no_sorry triangle

end ReciprocalSeamV4.RailTransfer
