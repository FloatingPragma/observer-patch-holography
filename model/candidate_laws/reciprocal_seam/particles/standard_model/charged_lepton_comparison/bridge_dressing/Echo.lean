import Mathlib.Tactic

namespace ReciprocalSeam.BridgeEcho

/-- In one position p in {0,..,4}, the sum of the four other
positions truncated above at p is (7*p-p^2)/2. -/
theorem one_visit (p : Fin 5) :
    2 * ((∑ j : Fin 5, min (p.val : ℤ) j.val) - p.val)
      = 7 * (p.val : ℤ) - (p.val : ℤ)^2 := by
  fin_cases p <;> norm_num [Fin.sum_univ_succ]

/-- P sums the positions of one label over n visits. M sums the four
truncated distances min(position i, position j) over those visits.
The two hypotheses are the sums of the four charged and four neutral
works involving that label as an upper in the charged arm. -/
theorem moments (n P M : ℤ)
    (charged : 70*n - 3*P - 4*M = 4*12*n)
    (neutral : 50*n + 9*P + 2*M = 4*19*n) :
    P = 2*n ∧ M = 4*n ∧ 3*P - 2*M + 4*n = 2*n := by
  constructor
  · linarith
  constructor <;> linarith

/-- Each visit contributes 4, 1 or 0 to squared distance from the centre.
The number k of end visits must lie between n/3 and n/2. -/
theorem end_bounds (n k inner centre : ℕ) (count : k + inner + centre = n)
    (squares : 4*k + inner = 2*n) : n ≤ 3*k ∧ 2*k ≤ n := by
  omega

/-- Every exposure has two end slots. A positive circuit of one to four
exposures cannot satisfy these bounds for all five labels. -/
theorem at_least_five (n a b c d e : ℕ) (positive : 0 < n)
    (sum : a+b+c+d+e = 2*n)
    (ha : n ≤ 3*a ∧ 2*a ≤ n)
    (hb : n ≤ 3*b ∧ 2*b ≤ n)
    (hc : n ≤ 3*c ∧ 2*c ≤ n)
    (hd : n ≤ 3*d ∧ 2*d ≤ n)
    (he : n ≤ 3*e ∧ 2*e ≤ n) : 5 ≤ n := by
  by_contra! h
  interval_cases n <;> omega

/-- A side charge s in thirds lowers the first signed reading by s.
In five visits the charged readings sum to 36 and the neutral ones to 39.
The equal material totals and the common exterior cancel. -/
def phase (s : ℚ) :=
  ((95/4 + (5*s^2 - 78*s)/36) - (15 + (5*s^2 - 72*s)/36))/3

theorem gap (s : ℚ) : phase s = 35/12 - s/18 := by
  unfold phase
  ring

theorem settings : phase 0 = 35/12 ∧ phase 1 = 103/36 := by
  norm_num [gap]

/-- A closed sequence of sharp permutations and diagonal phases acts
diagonally at the original words. Any two eigenvectors sharing a nonzero
word have the same eigenvalue. -/
theorem shared_word (z a b x y : ℂ) (ha : a ≠ 0) (hb : b ≠ 0)
    (first : z*a = x*a) (second : z*b = y*b) : x = y := by
  exact (mul_right_cancel₀ ha first).symm.trans (mul_right_cancel₀ hb second)

variable {ι : Type*}

/-- Classify the nonzero words by whether they contain the two letters
of a chosen upper pair. The class (true,true) contains only that pair. -/
noncomputable def cell (s : Finset ι) (r : ι → Bool × Bool) (v : ι → ℂ)
    (q : Bool × Bool) :=
  ∑ i ∈ s.filter (fun j => r j = q), v i

/-- Lowering sums to zero at each of the two chosen letters. Summing
over all five letters gives twice the total, which therefore vanishes. -/
theorem four_words (s : Finset ι) (r : ι → Bool × Bool) (v : ι → ℂ)
    (chosen : cell s r v (true,true) ≠ 0)
    (first : cell s r v (true,true) + cell s r v (true,false) = 0)
    (second : cell s r v (true,true) + cell s r v (false,true) = 0)
    (total : cell s r v (true,true) + cell s r v (true,false) +
        cell s r v (false,true) + cell s r v (false,false) = 0) :
    4 ≤ s.card := by
  have all : ∀ q, cell s r v q ≠ 0 := by
    rintro ⟨x,y⟩ d
    apply chosen
    cases x <;> cases y
    · linear_combination first + second + d - total
    · linear_combination second - d
    · linear_combination first - d
    · exact d
  have incl : Finset.univ ⊆ s.image r := by
    intro q _
    by_contra absent
    apply all q
    apply Finset.sum_eq_zero
    intro i hi
    obtain ⟨mem,eq⟩ := Finset.mem_filter.mp hi
    exact False.elim (absent (Finset.mem_image.mpr ⟨i,mem,eq⟩))
  have bound := (Finset.card_le_card incl).trans Finset.card_image_le
  simpa using bound

/-- Distinct eigenvalues of a diagonal comparison require disjoint
support. Three doublet eigenvalues would require twelve different words. -/
theorem at_most_two [Fintype ι] [DecidableEq ι] (count : Fintype.card ι = 10)
    (a b c : Finset ι) (ha : 4 ≤ a.card) (hb : 4 ≤ b.card) (hc : 4 ≤ c.card)
    (phase : ι → ℂ) (x y z : ℂ)
    (ax : ∀ i ∈ a, phase i = x) (by' : ∀ i ∈ b, phase i = y)
    (cz : ∀ i ∈ c, phase i = z)
    (xy : x ≠ y) (xz : x ≠ z) (yz : y ≠ z) : False := by
  have ab : Disjoint a b := by
    exact Finset.disjoint_left.mpr fun i u v => xy ((ax i u).symm.trans (by' i v))
  have abc : Disjoint (a ∪ b) c := by
    apply Finset.disjoint_left.mpr
    intro i u v
    rcases Finset.mem_union.mp u with h|h
    · exact xz ((ax i h).symm.trans (cz i v))
    · exact yz ((by' i h).symm.trans (cz i v))
  have bound := Finset.card_le_univ ((a ∪ b) ∪ c)
  rw [Finset.card_union_of_disjoint abc, Finset.card_union_of_disjoint ab, count] at bound
  omega

end ReciprocalSeam.BridgeEcho
