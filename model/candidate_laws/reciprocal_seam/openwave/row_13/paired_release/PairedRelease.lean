import Std

set_option autoImplicit false

namespace ReciprocalSeam.PairedRelease

/- At h = 1/3 let d be a common denominator.  Entries of a seam are the
oriented readings d E, d E₀ (the unit cut), and d C B (magnetic drift).
We keep the factor 72 in front of the conserved form Q throughout. -/
structure Seam where
  e : Int
  cut : Int
  drift : Int

structure Owner where
  x : Int
  y : Int
  z : Int

def total {α : Type} (xs : List α) (f : α → Int) : Int := (xs.map f).sum

def discrepancy (s : Seam) := 6*(s.e - s.cut) - s.drift

def electric (s : Seam) := 72*s.e*s.e - 24*s.e*s.drift

def slotSquares (o : Owner) := o.x*o.x + o.y*o.y + o.z*o.z

def balance (o : Owner) := o.x + o.y + o.z

private theorem nn (x : Int) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · have h' : x ≤ 0 := by omega
    exact Int.mul_nonneg_of_nonpos_of_nonpos h' h'

private theorem tri (os : List Owner) :
    total os (fun o => balance o * balance o) ≤ 3 * total os slotSquares := by
  induction os with
  | nil => simp [total]
  | cons o os ih =>
    have h₁ := nn (o.x - o.y)
    have h₂ := nn (o.x - o.z)
    have h₃ := nn (o.y - o.z)
    simp only [total, List.map_cons, List.sum_cons, balance, slotSquares] at *
    grind

private theorem integral (a : List Int) :
    a.sum ≤ total a (fun x => x*x) := by
  induction a with
  | nil => simp [total]
  | cons x a ih =>
    have hm : 0 ≤ x*(x-1) := by
      by_cases h : x ≤ 0
      · exact Int.mul_nonneg_of_nonpos_of_nonpos h (by omega)
      · exact Int.mul_nonneg (by omega) (by omega)
    simp only [total, List.map_cons, List.sum_cons] at *
    grind

/-- Each distinct vacant or zero-charge tip bordering a negative owner
contributes at least two to the integral mismatch sum after balancing. -/
theorem mismatch (vacant rest : List Int)
    (neg : ∀ x ∈ vacant, x ≤ -1)
    (net : vacant.sum + rest.sum = 0) :
    2 * (vacant.length : Int) ≤
      total vacant (fun x => x*x) + total rest (fun x => x*x) := by
  have h : 2 * (vacant.length : Int) + vacant.sum ≤ total vacant (fun x => x*x) := by
    clear net
    induction vacant with
    | nil => simp [total]
    | cons x xs ih =>
      have hx := neg x (by simp)
      have hn := ih (fun y hy => neg y (by simp [hy]))
      have hm : 0 ≤ (x+1)*(x-2) :=
        Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
      simp only [total, List.map_cons, List.sum_cons, List.length_cons, Int.natCast_succ] at *
      grind
  have hr := integral rest
  omega

private theorem identity (ss : List Seam) :
    total ss electric =
      2*total ss (fun s => discrepancy s * discrepancy s)
      + 144*total ss (fun s => s.e*s.cut)
      - 72*total ss (fun s => s.cut*s.cut)
      - 24*total ss (fun s => s.cut*s.drift)
      - 2*total ss (fun s => s.drift*s.drift) := by
  induction ss with
  | nil => simp [total]
  | cons s ss ih =>
    simp only [total, List.map_cons, List.sum_cons, discrepancy, electric] at *
    grind

/-- U is Σ corners_f (d B_f)², T is ‖d T B‖².  The area hypothesis is
the trivalent chart identity. The two incidence hypotheses are direct
tallies: two slots per seam and trivalent divergence 6 d (ρ − D E₀).
The left hand side is 72 d² times the asserted lower bound on Q. -/
theorem full_field (ss : List Seam) (os : List Owner)
    (vacant rest : List Int) (k b U T d : Int)
    (neg : ∀ x ∈ vacant, x ≤ -1)
    (net : vacant.sum + rest.sum = 0)
    (slots : total os slotSquares = 2 * total ss (fun s => discrepancy s * discrepancy s))
    (divergence : total os (fun o => balance o * balance o) =
      36 * (total vacant (fun x => x*x) + total rest (fun x => x*x))*d*d)
    (gauss : total ss (fun s => s.e*s.cut) = 3*k*d*d)
    (size : total ss (fun s => s.cut*s.cut) = b*d*d)
    (curl : total ss (fun s => s.cut*s.drift) = 0)
    (area : 3*U - 2*total ss (fun s => s.drift*s.drift) = T)
    (hU : 0 ≤ U) (hT : 0 ≤ T) :
    (216*k + 72*(3*k-b) + 24*(vacant.length : Int))*d*d ≤
      total ss electric + 12*U := by
  have hm := Int.mul_le_mul_of_nonneg_right (mismatch vacant rest neg net) (nn d)
  have ht := tri os
  have hi := identity ss
  grind

end ReciprocalSeam.PairedRelease
