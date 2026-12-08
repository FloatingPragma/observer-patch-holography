import Mathlib
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Finite facts of the observer protocol

WHAT IS PROVED.  Exact statements behind the observer protocol of the reciprocal
seam law, in the order an observer meets them.

* `catalogue_eq_ball`: the journal recursion (version `r + 1` of an owner joins
  its version `r` with version `r` of every enrolled neighbour, version `0` is
  the home record) holds at version `r` exactly the owners within enrolled
  distance `r`.
* `shared_order_irrefl`, `shared_order_trans`, `shared_order_least`: on an
  acyclic set of witnessed dependencies the transitive closure is a strict
  partial order, and it is contained in every transitive relation that contains
  the dependencies.  `three_chains_cycle`: three chains `a < b`, `b < c`,
  `c < a` that agree on their single shared events close a cycle, so pairwise
  agreement alone does not give a shared order.
* `strict_birth_joint_gauss`, `gauss_continuity`, `strict_birth_continuity`:
  both written words of a strict birth carry the blank input's joint
  stock-link Gauss values and total charge, and any change that keeps the
  joint Gauss values moves the stock charge of an endpoint by exactly the
  change of its outward link flux.
* `charge_pointer_injective`: a neutral three-bit pointer shifted by the stock
  charge in thirds separates the charge menu `{0, 1, -3}` (residues `0, 1, 5`).
  `sector_charges` and `sector_pointer_injective`: the colour and weak
  occupations `0 ≤ a ≤ 3`, `0 ≤ b ≤ 2` give the charges `-2a + 3b`, exactly the
  set `{0, ±1, ±2, ±3, ±4, ±6}`, whose residues modulo sixteen are distinct, so
  a four-bit pointer reads every sector.
* `source_phase_witness`, `phase_per_tick_ratio`, `accumulated_phase_ratio`,
  `feedback_probabilities_sum`: under the declared radial balance
  `r (1 - f) = 2 G M` with `G = 1`, `M = 3/8`, `r_A = 1`, `r_B = 25/12`, the
  lapse factors are `1/2` and `4/5`, the phase per recorded advance of reader B
  is `8/5` times that of reader A, and the ratio of their tick counts is one.
  The four outcome probabilities of the feedback protocol sum to one.
* `no_finite_ccr`: no pair of square matrices over a field of characteristic
  zero has a commutator equal to a nonzero multiple of the identity.  Exact
  canonical commutators need an infinite-dimensional representation, so a
  finite capacity statement for the field needs a declared cutoff.
* `affine_probe`: for an affine step `z (n + 1) = S (z n) + J n`, two runs with
  the same source history that differ by a probe `b` at step `m` differ by
  `S ^ k b` at step `m + k`, whatever the background.

USE.  The executable observer construction cites these statements for the
journal normal form, the least shared witnessed order, the joint Gauss sector of
the pair readers, the charge and sector pointers, the source-dependent phase
per recorded tick, the finite rank of canonical field reads and the background
independence of a calibrated field probe.

DECLARED INPUTS.  The enrolled graph, the witnessed dependencies, the stock
charges in thirds, the radial balance and the coupling constants enter as data.
The module proves no property of the settlement that produces them.

Axiom audit.  The module adds no axiom and uses no native decision procedure.
The audit lines at the end of the file show at most `propext`,
`Classical.choice` and `Quot.sound`.
-/

namespace EventAlgebra.ObserverProtocol

/-! ## Journals grow by enrolled distance -/

section Journal

variable {V : Type*} (G : SimpleGraph V)

/-- Owners within enrolled distance `r` of owner `i`. -/
def ball (i : V) (r : ℕ) : Set V := {j | ∃ p : G.Walk i j, p.length ≤ r}

/-- The journal recursion: the home record at version `0`; at version `r + 1`
the owner's version `r` together with version `r` of every enrolled
neighbour. -/
def catalogue : ℕ → V → Set V
  | 0, i => {i}
  | r + 1, i => catalogue r i ∪ ⋃ (j : V) (_ : G.Adj i j), catalogue r j

/-- **Journal normal form.**  The catalogue of owner `i` after version `r` is
the set of owners within enrolled distance `r`. -/
theorem catalogue_eq_ball (r : ℕ) (i : V) : catalogue G r i = ball G i r := by
  induction r generalizing i with
  | zero =>
    ext j
    simp only [catalogue, Set.mem_singleton_iff, ball, Set.mem_setOf_eq, Nat.le_zero]
    constructor
    · rintro rfl
      exact ⟨SimpleGraph.Walk.nil, rfl⟩
    · rintro ⟨p, hp⟩
      exact (SimpleGraph.Walk.eq_of_length_eq_zero hp).symm
  | succ r ih =>
    ext j
    simp only [catalogue, Set.mem_union, Set.mem_iUnion, ih, ball, Set.mem_setOf_eq]
    constructor
    · rintro (⟨p, hp⟩ | ⟨k, hk, p, hp⟩)
      · exact ⟨p, by omega⟩
      · exact ⟨SimpleGraph.Walk.cons hk p, by simp; omega⟩
    · rintro ⟨p, hp⟩
      cases p with
      | nil => exact Or.inl ⟨SimpleGraph.Walk.nil, by simp⟩
      | cons hk q =>
        simp only [SimpleGraph.Walk.length_cons] at hp
        exact Or.inr ⟨_, hk, q, by omega⟩

end Journal

/-! ## The least shared witnessed order -/

section Order

variable {E : Type*} (R : E → E → Prop)

/-- **Irreflexivity.**  If no witnessed dependency path returns to its start,
the transitive closure of the dependencies is irreflexive. -/
theorem shared_order_irrefl (hacyc : ∀ e, ¬ Relation.TransGen R e e) :
    ∀ e, ¬ Relation.TransGen R e e := hacyc

/-- **Transitivity.**  The transitive closure of the witnessed dependencies is
transitive. -/
theorem shared_order_trans {a b c : E} (hab : Relation.TransGen R a b)
    (hbc : Relation.TransGen R b c) : Relation.TransGen R a c :=
  Relation.TransGen.trans hab hbc

/-- **Least extension.**  Every transitive relation that contains the witnessed
dependencies contains their transitive closure. -/
theorem shared_order_least (T : E → E → Prop)
    (hT : ∀ {a b c : E}, T a b → T b c → T a c) (hR : ∀ a b, R a b → T a b) :
    ∀ a b, Relation.TransGen R a b → T a b := by
  intro a b h
  induction h with
  | single hab => exact hR _ _ hab
  | tail _ hbc ih => exact hT ih (hR _ _ hbc)

/-- Three events seen by three observers. -/
inductive Three
  | a
  | b
  | c
  deriving DecidableEq

/-- Three local chains `a < b`, `b < c` and `c < a`. -/
def threeChains : Three → Three → Prop
  | .a, .b => True
  | .b, .c => True
  | .c, .a => True
  | _, _ => False

/-- **Pairwise agreement is not enough.**  The three chains agree on every
single shared event and still close a cycle through `a`. -/
theorem three_chains_cycle : Relation.TransGen threeChains Three.a Three.a :=
  Relation.TransGen.tail
    (Relation.TransGen.tail
      (Relation.TransGen.single (show threeChains .a .b from trivial))
      (show threeChains .b .c from trivial))
    (show threeChains .c .a from trivial)

end Order

/-! ## Joint Gauss sector and charge continuity of a strict pair -/

/-- Gauss value at the former double `a`: stock charge minus the outward link
flux, both in thirds of the charge unit. -/
def gaussA (qa f : ℤ) : ℤ := qa - f

/-- Gauss value at the former vacancy `b`, for which the seam flux points
inward. -/
def gaussB (qb f : ℤ) : ℤ := qb + f

/-- **Joint Gauss sector of a strict birth.**  The blank input and word `0`
carry charges `(-3, 0)` with flux `f`; word `1` carries `(0, -3)` with flux
`f + 3`.  Both endpoints keep their Gauss values and the total charge. -/
theorem strict_birth_joint_gauss (f : ℤ) :
    gaussA (-3) f = gaussA 0 (f + 3) ∧ gaussB 0 f = gaussB (-3) (f + 3) ∧
      ((-3 : ℤ) + 0 = 0 + (-3)) := by
  exact ⟨by unfold gaussA; ring, by unfold gaussB; ring, by ring⟩

/-- **Continuity from Gauss.**  A change that keeps both Gauss values moves the
charge at `a` by the change of the outward flux, the charge at `b` by its
negative, and keeps the total charge. -/
theorem gauss_continuity (qa qb f qa' qb' f' : ℤ)
    (ha : gaussA qa f = gaussA qa' f') (hb : gaussB qb f = gaussB qb' f') :
    qa' - qa = f' - f ∧ qb' - qb = -(f' - f) ∧ qa' + qb' = qa + qb := by
  simp only [gaussA, gaussB] at ha hb
  refine ⟨?_, ?_, ?_⟩ <;> omega

/-- **Records of a strict birth.**  Relative to the pre-birth record
`(-3, 0; 0)`, the two post-birth records `(-3, 0; 0)` and `(0, -3; 3)` satisfy
`Δq_a = Δf`, `Δq_b = -Δf` and `Δ(q_a + q_b) = 0`. -/
theorem strict_birth_continuity :
    ((-3 : ℤ) - (-3) = 0 - 0 ∧ (0 : ℤ) - 0 = -(0 - 0) ∧ (-3 : ℤ) + 0 = -3 + 0) ∧
      ((0 : ℤ) - (-3) = 3 - 0 ∧ (-3 : ℤ) - 0 = -(3 - 0) ∧ (0 : ℤ) + (-3) = -3 + 0) := by
  norm_num

/-! ## Pointers for charge and sector readers -/

/-- **Charge pointer.**  Shifting a three-bit pointer by the stock charge in
thirds separates the charge menu `{0, 1, -3}`. -/
theorem charge_pointer_injective (a b : ℤ) (ha : a = 0 ∨ a = 1 ∨ a = -3)
    (hb : b = 0 ∨ b = 1 ∨ b = -3) (h : a % 8 = b % 8) : a = b := by
  rcases ha with rfl | rfl | rfl <;> rcases hb with rfl | rfl | rfl <;> omega

/-- The eleven sector charges of the exterior register. -/
def sectorCharges : Finset ℤ := {0, 1, -1, 2, -2, 3, -3, 4, -4, 6, -6}

/-- **Sector charges.**  Colour occupation `a ≤ 3` and weak occupation `b ≤ 2`
give the charges `-2a + 3b`, which are exactly the eleven sector charges. -/
theorem sector_charges :
    ((Finset.range 4 ×ˢ Finset.range 3).image
      (fun p : ℕ × ℕ => -2 * (p.1 : ℤ) + 3 * (p.2 : ℤ))) = sectorCharges := by
  decide

/-- **Sector pointer.**  The eleven sector charges have distinct residues
modulo sixteen, so a four-bit pointer separates them. -/
theorem sector_pointer_injective :
    ∀ a ∈ sectorCharges, ∀ b ∈ sectorCharges, a % 16 = b % 16 → a = b := by
  decide

/-! ## Source-dependent phase per recorded tick -/

/-- Squared lapse of the declared radial balance `r (1 - f) = 2 G M`. -/
def lapseSq (G M r : ℚ) : ℚ := 1 - 2 * G * M / r

/-- **Exact witness.**  With `G = 1`, `M = 3/8`, `r_A = 1` and `r_B = 25/12`
the squared lapses are `(1/2)^2` and `(4/5)^2`, whose square roots have ratio
`8/5`; with `M = 0` both squared lapses are one. -/
theorem source_phase_witness :
    lapseSq 1 (3 / 8) 1 = (1 / 2) ^ 2 ∧ lapseSq 1 (3 / 8) (25 / 12) = (4 / 5) ^ 2 ∧
      (4 / 5 : ℚ) / (1 / 2) = 8 / 5 ∧ lapseSq 1 0 1 = 1 ∧ lapseSq 1 0 (25 / 12) = 1 := by
  norm_num [lapseSq]

/-- **Phase per recorded advance.**  With a common gate angle `Ωh ≠ 0` the
phases per advance `Ωh √(16/25)` and `Ωh √(1/4)` have ratio `8/5`. -/
theorem phase_per_tick_ratio (Ωh : ℝ) (hΩ : Ωh ≠ 0) :
    (Ωh * Real.sqrt (16 / 25)) / (Ωh * Real.sqrt (1 / 4)) = 8 / 5 := by
  have h1 : Real.sqrt (16 / 25) = 4 / 5 := by
    rw [show (16 / 25 : ℝ) = (4 / 5) ^ 2 by norm_num]
    exact Real.sqrt_sq (by norm_num)
  have h2 : Real.sqrt (1 / 4) = 1 / 2 := by
    rw [show (1 / 4 : ℝ) = (1 / 2) ^ 2 by norm_num]
    exact Real.sqrt_sq (by norm_num)
  rw [h1, h2, mul_div_mul_left _ _ hΩ]
  norm_num

/-- **Equal ticks, different phases.**  Two readers that both commit `n > 0`
advance records accumulate phases `n θ_A` and `n θ_B`: the ratio of the phases
is `θ_B / θ_A` while the ratio of their tick counts is one. -/
theorem accumulated_phase_ratio (n : ℕ) (hn : 0 < n) (θA θB : ℝ) :
    ((n : ℝ) * θB) / ((n : ℝ) * θA) = θB / θA ∧ (n : ℝ) / (n : ℝ) = 1 := by
  have hn' : (n : ℝ) ≠ 0 := by exact_mod_cast hn.ne'
  exact ⟨mul_div_mul_left _ _ hn', div_self hn'⟩

/-- **Feedback protocol.**  After an `X` read that selects `HOLD` on `+1` and
one more advance on `-1` before a `Y` read, the four joint probabilities
`(1 + c)/4`, `(1 + c)/4`, `(1 - c)(1 - s)/4`, `(1 - c)(1 + s)/4` sum to one. -/
theorem feedback_probabilities_sum (c s : ℝ) :
    (1 + c) / 4 + (1 + c) / 4 + (1 - c) * (1 - s) / 4 + (1 - c) * (1 + s) / 4 = 1 := by
  ring

/-! ## No exact canonical commutator in finite dimension -/

/-- **Finite dimension forbids exact canonical commutators.**  The trace of a
commutator vanishes while the trace of `c • 1` is `c` times the dimension. -/
theorem no_finite_ccr {ι : Type*} [Fintype ι] [DecidableEq ι] [Nonempty ι]
    {K : Type*} [Field K] [CharZero K] (A B : Matrix ι ι K) (c : K) (hc : c ≠ 0) :
    A * B - B * A ≠ c • (1 : Matrix ι ι K) := by
  intro h
  have ht := congrArg Matrix.trace h
  rw [Matrix.trace_sub, Matrix.trace_mul_comm A B, sub_self, Matrix.trace_smul,
    Matrix.trace_one, smul_eq_mul] at ht
  have hcard : (Fintype.card ι : K) ≠ 0 := by
    exact_mod_cast Fintype.card_ne_zero
  exact (mul_ne_zero hc hcard) ht.symm

/-! ## A calibrated probe does not see the background -/

/-- **Affine probe.**  Two runs of the step `z (n + 1) = S (z n) + J n` with the
same source history that differ by `b` at step `m` differ by `S ^ k b` at step
`m + k`. -/
theorem affine_probe {R M : Type*} [Ring R] [AddCommGroup M] [Module R M]
    (S : Module.End R M) (J : ℕ → M) (z z' : ℕ → M)
    (hz : ∀ n, z (n + 1) = S (z n) + J n) (hz' : ∀ n, z' (n + 1) = S (z' n) + J n)
    (m : ℕ) (b : M) (hb : z' m = z m + b) :
    ∀ k, z' (m + k) - z (m + k) = (S ^ k) b := by
  intro k
  induction k with
  | zero => simp [hb]
  | succ k ih =>
    rw [← add_assoc, hz', hz, add_sub_add_right_eq_sub, ← map_sub, ih, pow_succ',
      Module.End.mul_apply]

assert_no_sorry catalogue_eq_ball
assert_no_sorry shared_order_least
assert_no_sorry three_chains_cycle
assert_no_sorry strict_birth_joint_gauss
assert_no_sorry gauss_continuity
assert_no_sorry strict_birth_continuity
assert_no_sorry charge_pointer_injective
assert_no_sorry sector_charges
assert_no_sorry sector_pointer_injective
assert_no_sorry source_phase_witness
assert_no_sorry phase_per_tick_ratio
assert_no_sorry accumulated_phase_ratio
assert_no_sorry feedback_probabilities_sum
assert_no_sorry no_finite_ccr
assert_no_sorry affine_probe

#print axioms catalogue_eq_ball
#print axioms shared_order_irrefl
#print axioms shared_order_trans
#print axioms shared_order_least
#print axioms three_chains_cycle
#print axioms strict_birth_joint_gauss
#print axioms gauss_continuity
#print axioms strict_birth_continuity
#print axioms charge_pointer_injective
#print axioms sector_charges
#print axioms sector_pointer_injective
#print axioms source_phase_witness
#print axioms phase_per_tick_ratio
#print axioms accumulated_phase_ratio
#print axioms feedback_probabilities_sum
#print axioms no_finite_ccr
#print axioms affine_probe

end EventAlgebra.ObserverProtocol
