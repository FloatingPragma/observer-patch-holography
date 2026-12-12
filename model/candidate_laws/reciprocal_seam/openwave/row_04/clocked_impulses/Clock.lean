import Mathlib.Topology.MetricSpace.Isometry

/-! Delays compose for an arbitrary isometry, even on a larger space.
The detector bound on the individual comparison errors is a hypothesis. -/
namespace ReciprocalSeam.OW04.ClockedImpulses

variable {X Y : Type} [MetricSpace Y]

def Covers (T : Y → Y) (F : X → X) (B : X → Y) (n : ℕ) (e : ℝ) : Prop :=
  ∀ x, dist (T^[n] (B x)) (B (F^[n] x)) ≤ e

theorem keeps {T : Y → Y} (iso : Isometry T) (n : ℕ) (x y : Y) :
    dist (T^[n] x) (T^[n] y) = dist x y := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply', Function.iterate_succ_apply', iso.dist_eq, ih]

theorem append {T : Y → Y} {F : X → X} {B : X → Y} {n m : ℕ} {a b : ℝ}
    (iso : Isometry T) (hn : Covers T F B n a) (hm : Covers T F B m b) :
    Covers T F B (m + n) (a + b) := by
  intro x
  rw [Function.iterate_add_apply, Function.iterate_add_apply]
  apply le_trans (dist_triangle _ (T^[m] (B (F^[n] x))) _)
  rw [keeps iso m]
  exact add_le_add (hn x) (hm (F^[n] x))

/-- Both trials go forward. The later common segment preserves distance. -/
theorem cancel {T : Y → Y} {F : X → X} {B : X → Y} {n m : ℕ} {a b : ℝ}
    (iso : Isometry T) (hp : Covers T F B (m + n) a) (hm : Covers T F B m b) :
    Covers T F B n (a + b) := by
  intro x
  rw [← keeps iso m]
  apply le_trans (dist_triangle _ (B (F^[m] (F^[n] x))) _)
  rw [dist_comm (B _)]
  have h := hp x
  rw [Function.iterate_add_apply, Function.iterate_add_apply] at h
  exact add_le_add h (hm (F^[n] x))

theorem change_basis {T : Y → Y} {F : X → X} {A B : X → Y} {n : ℕ} {a b : ℝ}
    (iso : Isometry T) (h : Covers T F B n a) (e : ∀ x, dist (A x) (B x) ≤ b) :
    Covers T F A n (b + a + b) := by
  intro x
  apply le_trans (dist_triangle _ (B (F^[n] x)) _)
  rw [dist_comm (B _)]
  refine add_le_add ?_ (e _)
  apply le_trans (dist_triangle _ (T^[n] (B x)) _)
  rw [keeps iso n]
  exact add_le_add (e x) (h x)

end ReciprocalSeam.OW04.ClockedImpulses
