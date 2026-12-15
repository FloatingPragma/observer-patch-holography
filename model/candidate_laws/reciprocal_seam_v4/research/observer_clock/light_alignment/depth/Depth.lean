import Init

/-!
Scalar checks for the finite axis comparison and for the second
return of an enlarged reciprocal propagator.
-/

namespace ReciprocalSeam.Guide.Depth

open Lean.Grind

section
variable {F V : Type} [CommRing F]

/-- A unit write u with first and second columns x,y. The recurrence
is required on each probe. The term outside records the squared norm
missing from the visible part of the midpoint column. -/
theorem hiddenSquare (dot : V → V → F) (T : V → V) (u x y : V)
    (visible outside : F)
    (unit : dot u u = 1)
    (reciprocal : ∀ a b, dot a (T b) = dot (T a) b)
    (first : ∀ a, dot a x = 2*dot a (T u) - dot a u)
    (second : ∀ a, dot a y = 2*dot a (T x) - dot a u)
    (projection : dot (T u) (T u) = visible + outside) :
    4*outside = 2 + dot u x + dot u y - 4*visible := by
  have h := first u
  have hx := first (T u)
  have hy := second u
  have hr := reciprocal u x
  have hu := reciprocal u u
  grind

/-- On one decaying axis, ratio r to the next layer and surface
response g for a unit source satisfy the interior and boundary
equations. Eliminating r gives the squared response. -/
theorem surface (r g t : F)
    (interior : 2*r = t*(1+r*r))
    (boundary : g*(1-t*r) = 1) :
    g^2*(1-t^2) = 1 := by
  have eq : (1-t*r)^2 = 1-t^2 := by grind
  have h : (g*(1-t*r))^2 = 1 := by rw [boundary]; grind
  grind
end

/-- A row of nonnegative weights in a common integer unit, with a
term of the average in its own common unit. -/
structure Row where
  old : Int
  new : Int
  term : Int

def ordered (a b : Row) : Prop :=
  0 ≤ (a.old*b.new - a.new*b.old)*(b.term-a.term)

def weight (f : Row → Int) (xs : List Row) := (xs.map f).sum
def total (f : Row → Int) (xs : List Row) :=
  (xs.map (fun x => f x * x.term)).sum

theorem single (a : Row) (xs : List Row)
    (ok : ∀ b ∈ xs, ordered a b) :
    a.new*a.term*weight Row.old xs + a.old*total Row.new xs ≥
    a.old*a.term*weight Row.new xs + a.new*total Row.old xs := by
  induction xs with
  | nil => simp [weight, total]
  | cons b xs ih =>
    have h := ok b (by simp)
    have rest := ih (fun c hc => ok c (by simp [hc]))
    unfold ordered at h
    simp only [weight, total, List.map_cons, List.sum_cons] at rest ⊢
    grind

/-- Cross multiplication of the two finite weighted averages.
The ordering hypothesis is the pairwise comparison of terms and
relative weights. Zero weights are allowed. -/
theorem higherBound (xs : List Row)
    (ok : ∀ a ∈ xs, ∀ b ∈ xs, ordered a b) :
    total Row.old xs * weight Row.new xs ≤
    total Row.new xs * weight Row.old xs := by
  induction xs with
  | nil => simp [total, weight]
  | cons a xs ih =>
    have h := single a xs (fun b hb => ok a (by simp) b (by simp [hb]))
    have rest := ih (fun b hb c hc => ok b (by simp [hb]) c (by simp [hc]))
    simp only [weight, total, List.map_cons, List.sum_cons] at h rest ⊢
    grind

end ReciprocalSeam.Guide.Depth
