import ObserverPatchHolography.CoreAxioms

/-! A passive chart on a signed pulse and a memory test on the two
oriented readings. No numerical rate or entropy weight is used in the
variance argument. The interface and the archive are checked separately. -/
namespace Crossing.Hinge.Cut
set_option autoImplicit false

abbrev Port := Fin 12
abbrev Chart := Equiv.Perm Port
abbrev Pulse := (Port → ℤ) × ℤ

def move (s r : Chart) (d : Pulse) : Pulse :=
  (fun i => d.1 (s.symm (r i)), d.2)

def bins (s : Chart) (d : Pulse) : Pulse :=
  (fun i => d.1 (s.symm i), d.2)

theorem passive (s r : Chart) (d : Pulse) : bins r (move s r d) = bins s d := by
  simp [bins, move]

def meanings {L : Type} (decode : Pulse → L) :
    OPH.CoreAxioms.MeaningNaturality Pulse L Chart where
  interpret s d := decode (bins s d)
  dataTransport := move
  meaningTransport _ _ := id
  natural := by intro r s d; simp [passive]

/-- Any fixed list of shared occurrences, including repeated entries. -/
theorem restrict_to {I L : Type} (decode : Pulse → L)
    (s r : I → Chart) (d : I → Pulse) (selected : List I) :
    selected.map (fun i => decode (bins (r i) (move (s i) (r i) (d i)))) =
    selected.map (fun i => decode (bins (s i) (d i))) := by
  simp [passive]

variable {I : Type} [Fintype I]

/-- A common contrast in one component gives first moment c and product
moment c². A cut removing the first reply as a source of the second
identifies the product moment with the square of the pooled contrast. -/
theorem no_switch (w c : I → ℝ) (m : ℝ)
    (pos : ∀ i, 0 < w i)
    (unit : ∑ i, w i = 1) (mean : ∑ i, w i * c i = m)
    (cut : ∑ i, w i * c i ^ 2 = m ^ 2) : ∀ i, c i = m := by
  have zero : ∑ i, w i * (c i - m)^2 = 0 := by
    have expand (i : I) :
        w i * (c i - m)^2 = w i * c i^2 - 2*m*(w i * c i) + m^2*w i := by ring
    simp_rw [expand]
    rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
      ← Finset.mul_sum, unit, mean, cut]
    ring
  intro i
  have one := (Finset.sum_eq_zero_iff_of_nonneg
    (fun j _ => mul_nonneg (pos j).le (sq_nonneg (c j - m)))).mp zero i (Finset.mem_univ i)
  have sq := (mul_eq_zero.mp one).resolve_left (pos i).ne'
  nlinarith [sq]

/-- A public cut requires only exchange of second answers between two
independent repetitions. It does not choose a contrast. -/
theorem splice (a b c d : ℝ) (total : a + b + c + d = 1)
    (swap : a*d = b*c) :
    a-b-c+d = (a+b-c-d) * (a-b+c-d) := by
  linear_combination -(a-b-c+d) * total + 4 * swap

#print axioms meanings
#print axioms restrict_to
#print axioms no_switch
#print axioms splice
end Crossing.Hinge.Cut
