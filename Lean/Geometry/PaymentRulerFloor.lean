import Mathlib.Algebra.BigOperators.Field
import Mathlib.Algebra.QuadraticDiscriminant
import Mathlib.Analysis.SpecialFunctions.BinaryEntropy
import Mathlib.Data.Fintype.BigOperators
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# A floor for the payment ruler from sender information

WHAT IS READ.  Two senders, chosen with equal odds, each launch payments into a reciprocal
service of working sites `ι`. A payment ends at one of the engaged gates, a set `K` of sites,
or in the pooled remainder. The readings are the two terminal distributions `p` and `q` on
`Option ι`: `some i` names the gate at site `i`, `none` the remainder.

WHAT IS ASSUMED.  `L` is the grounded Laplacian of the service: a symmetric positive definite
real matrix whose off-diagonal entries are nonpositive and whose diagonal entry at an engaged
gate, the number of its doors, is at most three. The gate difference `gap p q` is the
difference of the two first-hit probabilities at each site. The contraction of the pair's
squared range when the gates engage is `δᵀ L⁻¹ δ` for `δ = gap p q`; this identity is the
first-hit decomposition of the service and enters here as the definition `rangeLoss`.

WHAT FOLLOWS.
* `sq_dotProduct_le`: `(uᵀ δ)² ≤ (δᵀ L⁻¹ δ) (uᵀ L u)`, the Cauchy-Schwarz inequality in the
  pairing of `L⁻¹` with `L`.
* `sq_dotProduct_le_of_energy_le`: hence `(uᵀ δ)² ≤ 3 m · δᵀ L⁻¹ δ` when `uᵀ L u ≤ 3 m`.
* `oneOn_energy_le`: the energy `uᵀ L u` of the vector that is one on a set of gates and zero
  elsewhere is at most three times their number.
* `senderInformation_le_totalVariation`: the information in bits that the terminal gives about
  which of the two senders paid is at most the total variation distance of the two terminal
  distributions, from `1 - h₂(t) ≤ |2t - 1|` (`one_sub_abs_le_bitEntropy`).
* `rangeLoss_floor` and `rangeLoss_floor_div`: `I² ≤ 3 k ΔR` for `k` engaged gates, so
  `ΔR ≥ I² / (3 k)`.
* `gap_sq_le_rangeLoss`: a gap `g` at one gate gives `g² ≤ 3 ΔR`.
* `rangeLoss_pos_iff_ne` and `senderInformation_eq_zero_iff`: `ΔR > 0` exactly when the two
  terminal distributions differ, and the information vanishes exactly when they agree.

The module proves no property of a repair or a schedule. The Laplacian, the terminal
distributions and the identification of `δᵀ L⁻¹ δ` with a change of squared range are inputs.

Axiom audit.  The module adds no axiom and uses no native decision procedure. The audit
lines at the end of the file show at most `propext`, `Classical.choice` and `Quot.sound`.
-/

namespace OPH.PaymentRulerFloor

open Matrix Finset

/-! ## Information about the sender -/

section Information

variable {X : Type*} [Fintype X]

/-- Binary entropy in bits. -/
noncomputable def bitEntropy (t : ℝ) : ℝ := Real.binEntropy t / Real.log 2

/-- The information, in bits, that the terminal gives about which of two equally likely senders
paid: one bit minus the average, over terminals, of the entropy of the posterior over the
sender. A terminal of odds `(p x + q x) / 2` has posterior `p x / (p x + q x)` for the first
sender. -/
noncomputable def senderInformation (p q : X → ℝ) : ℝ :=
  1 - ∑ x, (p x + q x) / 2 * bitEntropy (p x / (p x + q x))

/-- The total variation distance of two distributions on a finite set. -/
noncomputable def totalVariation (p q : X → ℝ) : ℝ := (∑ x, |p x - q x|) / 2

/-- Binary entropy is at most one bit. -/
theorem bitEntropy_le_one (t : ℝ) : bitEntropy t ≤ 1 := by
  rw [bitEntropy, div_le_one (Real.log_pos one_lt_two)]
  exact Real.binEntropy_le_log_two

/-- One equally likely bit has one bit of entropy. -/
theorem bitEntropy_two_inv : bitEntropy 2⁻¹ = 1 := by
  rw [bitEntropy, Real.binEntropy_two_inv, div_self (Real.log_pos one_lt_two).ne']

/-- **The chord bound.** Binary entropy in bits lies above the two chords from its maximum to
its endpoints: `1 - |2t - 1| ≤ h₂(t)` on `[0, 1]`. -/
theorem one_sub_abs_le_bitEntropy {t : ℝ} (h0 : 0 ≤ t) (h1 : t ≤ 1) :
    1 - |2 * t - 1| ≤ bitEntropy t := by
  have hlog : 0 < Real.log 2 := Real.log_pos one_lt_two
  rw [bitEntropy, le_div_iff₀ hlog]
  have hc := Real.strictConcave_binEntropy.concaveOn
  have hz : (0 : ℝ) ∈ Set.Icc (0 : ℝ) 1 := ⟨le_rfl, zero_le_one⟩
  have hm : (2⁻¹ : ℝ) ∈ Set.Icc (0 : ℝ) 1 := ⟨by norm_num, by norm_num⟩
  have ho : (1 : ℝ) ∈ Set.Icc (0 : ℝ) 1 := ⟨zero_le_one, le_rfl⟩
  rcases le_total t 2⁻¹ with ht | ht
  · have key := hc.2 hz hm (show (0 : ℝ) ≤ 1 - 2 * t by linarith)
      (show (0 : ℝ) ≤ 2 * t by linarith) (show 1 - 2 * t + 2 * t = (1 : ℝ) by ring)
    have hpt : (1 - 2 * t) • (0 : ℝ) + (2 * t) • (2⁻¹ : ℝ) = t := by
      rw [smul_eq_mul, smul_eq_mul]; ring
    rw [hpt, smul_eq_mul, smul_eq_mul, Real.binEntropy_zero, Real.binEntropy_two_inv] at key
    rw [abs_of_nonpos (show 2 * t - 1 ≤ 0 by linarith)]
    nlinarith [key]
  · have key := hc.2 hm ho (show (0 : ℝ) ≤ 2 - 2 * t by linarith)
      (show (0 : ℝ) ≤ 2 * t - 1 by linarith) (show 2 - 2 * t + (2 * t - 1) = (1 : ℝ) by ring)
    have hpt : (2 - 2 * t) • (2⁻¹ : ℝ) + (2 * t - 1) • (1 : ℝ) = t := by
      rw [smul_eq_mul, smul_eq_mul]; ring
    rw [hpt, smul_eq_mul, smul_eq_mul, Real.binEntropy_one, Real.binEntropy_two_inv] at key
    rw [abs_of_nonneg (show (0 : ℝ) ≤ 2 * t - 1 by linarith)]
    nlinarith [key]

/-- For two distributions the information is the average, over terminals, of one bit minus the
entropy of the posterior. -/
theorem senderInformation_eq (p q : X → ℝ) (hp1 : ∑ x, p x = 1) (hq1 : ∑ x, q x = 1) :
    senderInformation p q = ∑ x, (p x + q x) / 2 * (1 - bitEntropy (p x / (p x + q x))) := by
  have hw : ∑ x, (p x + q x) / 2 = 1 := by
    rw [← Finset.sum_div, Finset.sum_add_distrib, hp1, hq1]; norm_num
  simp only [senderInformation, mul_sub, mul_one, Finset.sum_sub_distrib, hw]

/-- The information about the sender is nonnegative. -/
theorem senderInformation_nonneg (p q : X → ℝ) (hp : ∀ x, 0 ≤ p x) (hq : ∀ x, 0 ≤ q x)
    (hp1 : ∑ x, p x = 1) (hq1 : ∑ x, q x = 1) : 0 ≤ senderInformation p q := by
  rw [senderInformation_eq p q hp1 hq1]
  exact Finset.sum_nonneg fun x _ =>
    mul_nonneg (by linarith [hp x, hq x]) (sub_nonneg.2 (bitEntropy_le_one _))

/-- **Information is at most variation.** The information in bits that the terminal gives about
which of two equally likely senders paid is at most the total variation distance of their
terminal distributions. -/
theorem senderInformation_le_totalVariation (p q : X → ℝ) (hp : ∀ x, 0 ≤ p x)
    (hq : ∀ x, 0 ≤ q x) (hp1 : ∑ x, p x = 1) (hq1 : ∑ x, q x = 1) :
    senderInformation p q ≤ totalVariation p q := by
  have hT : totalVariation p q = ∑ x, |p x - q x| / 2 := by
    rw [totalVariation, Finset.sum_div]
  rw [senderInformation_eq p q hp1 hq1, hT]
  refine Finset.sum_le_sum fun x _ => ?_
  rcases (add_nonneg (hp x) (hq x)).eq_or_lt with hz | hpos
  · have hpx : p x = 0 := by linarith [hp x, hq x]
    have hqx : q x = 0 := by linarith [hp x, hq x]
    rw [hpx, hqx]
    norm_num
  · have hne : p x + q x ≠ 0 := hpos.ne'
    have ht0 : 0 ≤ p x / (p x + q x) := div_nonneg (hp x) hpos.le
    have ht1 : p x / (p x + q x) ≤ 1 := (div_le_one hpos).2 (by linarith [hq x])
    have hb := one_sub_abs_le_bitEntropy ht0 ht1
    have h2t : |2 * (p x / (p x + q x)) - 1| = |p x - q x| / (p x + q x) := by
      have e : 2 * (p x / (p x + q x)) - 1 = (p x - q x) / (p x + q x) := by
        rw [mul_div_assoc', div_sub_one hne]
        congr 1
        ring
      rw [e, abs_div, abs_of_pos hpos]
    calc (p x + q x) / 2 * (1 - bitEntropy (p x / (p x + q x)))
        ≤ (p x + q x) / 2 * |2 * (p x / (p x + q x)) - 1| :=
          mul_le_mul_of_nonneg_left (by linarith) (by linarith)
      _ = |p x - q x| / 2 := by
          rw [h2t, div_mul_div_comm, mul_comm (p x + q x) |p x - q x|,
            mul_div_mul_right _ _ hne]

/-- The information about the sender vanishes exactly when the two terminal distributions
agree. -/
theorem senderInformation_eq_zero_iff (p q : X → ℝ) (hp : ∀ x, 0 ≤ p x) (hq : ∀ x, 0 ≤ q x)
    (hp1 : ∑ x, p x = 1) (hq1 : ∑ x, q x = 1) : senderInformation p q = 0 ↔ p = q := by
  have hlog : Real.log 2 ≠ 0 := (Real.log_pos one_lt_two).ne'
  have hterm : ∀ x, 0 ≤ (p x + q x) / 2 * (1 - bitEntropy (p x / (p x + q x))) := fun x =>
    mul_nonneg (by linarith [hp x, hq x]) (sub_nonneg.2 (bitEntropy_le_one _))
  rw [senderInformation_eq p q hp1 hq1, Finset.sum_eq_zero_iff_of_nonneg fun x _ => hterm x]
  constructor
  · intro h
    funext x
    have hx := h x (Finset.mem_univ x)
    rcases (add_nonneg (hp x) (hq x)).eq_or_lt with hz | hpos
    · linarith [hp x, hq x]
    · have h2 : (p x + q x) / 2 ≠ 0 := (div_pos hpos two_pos).ne'
      have h3 : bitEntropy (p x / (p x + q x)) = 1 := by
        have := (mul_eq_zero.1 hx).resolve_left h2
        linarith
      rw [bitEntropy, div_eq_one_iff_eq hlog, Real.binEntropy_eq_log_two,
        div_eq_iff hpos.ne'] at h3
      linarith
  · rintro rfl x _
    by_cases hz : p x + p x = 0
    · rw [hz, zero_div, zero_mul]
    · have hhalf : p x / (p x + p x) = 2⁻¹ := by
        rw [div_eq_iff hz]
        ring
      rw [hhalf, bitEntropy_two_inv, sub_self, mul_zero]

end Information

/-! ## The response pairing -/

section Pairing

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The contraction `δᵀ L⁻¹ δ` of a pair's squared range for the gate difference `δ`. -/
noncomputable def rangeLoss (L : Matrix ι ι ℝ) (δ : ι → ℝ) : ℝ := δ ⬝ᵥ (L⁻¹ *ᵥ δ)

/-- The vector that is one on the set `A` of sites and zero elsewhere. -/
noncomputable def oneOn (A : Finset ι) (i : ι) : ℝ := if i ∈ A then 1 else 0

/-- The difference of the two senders' first-hit probabilities at each site. -/
noncomputable def gap (p q : Option ι → ℝ) (i : ι) : ℝ := p (some i) - q (some i)

/-- **Cauchy-Schwarz in the response pairing.** For a symmetric positive definite `L`, the
square of the pairing of `u` with `δ` is at most `δᵀ L⁻¹ δ` times the energy `uᵀ L u`. -/
theorem sq_dotProduct_le (L : Matrix ι ι ℝ) (hL : L.PosDef) (δ u : ι → ℝ) :
    (u ⬝ᵥ δ) ^ 2 ≤ rangeLoss L δ * (u ⬝ᵥ (L *ᵥ u)) := by
  have hdet : IsUnit L.det := (Matrix.isUnit_iff_isUnit_det L).mp hL.isUnit
  have hT : Lᵀ = L := by
    have h := hL.isHermitian.eq
    rwa [conjTranspose_eq_transpose_of_trivial] at h
  have hsymm : ∀ x y : ι → ℝ, x ⬝ᵥ (L *ᵥ y) = y ⬝ᵥ (L *ᵥ x) := by
    intro x y
    rw [dotProduct_mulVec, ← mulVec_transpose, hT, dotProduct_comm]
  obtain ⟨v, hv⟩ : ∃ v, v = L⁻¹ *ᵥ δ := ⟨_, rfl⟩
  have hLv : L *ᵥ v = δ := by
    rw [hv, mulVec_mulVec, mul_nonsing_inv L hdet, one_mulVec]
  have hR : rangeLoss L δ = v ⬝ᵥ (L *ᵥ v) := by
    rw [rangeLoss, ← hv, hLv, dotProduct_comm]
  have huδ : u ⬝ᵥ δ = u ⬝ᵥ (L *ᵥ v) := by rw [hLv]
  have hq : ∀ t : ℝ, 0 ≤ (v ⬝ᵥ (L *ᵥ v)) * (t * t) + (-2 * (u ⬝ᵥ (L *ᵥ v))) * t +
      u ⬝ᵥ (L *ᵥ u) := by
    intro t
    have hpsd := hL.posSemidef.dotProduct_mulVec_nonneg (u - t • v)
    rw [star_trivial] at hpsd
    have hexp : (u - t • v) ⬝ᵥ (L *ᵥ (u - t • v)) = (v ⬝ᵥ (L *ᵥ v)) * (t * t) +
        (-2 * (u ⬝ᵥ (L *ᵥ v))) * t + u ⬝ᵥ (L *ᵥ u) := by
      simp only [mulVec_sub, mulVec_smul, sub_dotProduct, dotProduct_sub, smul_dotProduct,
        dotProduct_smul, smul_eq_mul]
      rw [hsymm v u]
      ring
    rw [hexp] at hpsd
    exact hpsd
  have hdisc := discrim_le_zero hq
  rw [discrim] at hdisc
  rw [hR, huδ]
  nlinarith [hdisc]

/-- The contraction `δᵀ L⁻¹ δ` is nonnegative for a positive definite `L`. -/
theorem rangeLoss_nonneg (L : Matrix ι ι ℝ) (hL : L.PosDef) (δ : ι → ℝ) :
    0 ≤ rangeLoss L δ := by
  have h := hL.inv.posSemidef.dotProduct_mulVec_nonneg δ
  rwa [star_trivial] at h

/-- The contraction `δᵀ L⁻¹ δ` is positive exactly when `δ` differs from zero. -/
theorem rangeLoss_pos_iff (L : Matrix ι ι ℝ) (hL : L.PosDef) (δ : ι → ℝ) :
    0 < rangeLoss L δ ↔ δ ≠ 0 := by
  constructor
  · rintro h rfl
    simp [rangeLoss] at h
  · intro hδ
    have h := hL.inv.dotProduct_mulVec_pos hδ
    rwa [star_trivial] at h

/-- **A test vector of bounded energy.** If the energy of `u` is at most `3 m`, then
`(uᵀ δ)² ≤ 3 m · δᵀ L⁻¹ δ`. -/
theorem sq_dotProduct_le_of_energy_le (L : Matrix ι ι ℝ) (hL : L.PosDef) (δ u : ι → ℝ) (m : ℝ)
    (hu : u ⬝ᵥ (L *ᵥ u) ≤ 3 * m) : (u ⬝ᵥ δ) ^ 2 ≤ 3 * m * rangeLoss L δ := by
  have hcs := sq_dotProduct_le L hL δ u
  have hR0 := rangeLoss_nonneg L hL δ
  calc (u ⬝ᵥ δ) ^ 2 ≤ rangeLoss L δ * (u ⬝ᵥ (L *ᵥ u)) := hcs
    _ ≤ rangeLoss L δ * (3 * m) := mul_le_mul_of_nonneg_left hu hR0
    _ = 3 * m * rangeLoss L δ := by ring

/-- Pairing with the vector that is one on `A` sums over `A`. -/
theorem oneOn_dotProduct (A : Finset ι) (δ : ι → ℝ) : oneOn A ⬝ᵥ δ = ∑ i ∈ A, δ i := by
  simp only [dotProduct, oneOn, boole_mul, Finset.sum_ite_mem, Finset.univ_inter]

/-- The energy of the vector that is one on `A` is the sum of the entries of `L` within `A`. -/
theorem oneOn_energy (L : Matrix ι ι ℝ) (A : Finset ι) :
    oneOn A ⬝ᵥ (L *ᵥ oneOn A) = ∑ i ∈ A, ∑ j ∈ A, L i j := by
  simp only [dotProduct, mulVec, oneOn, boole_mul, mul_boole, Finset.sum_ite_mem,
    Finset.univ_inter]

/-- **The cut energy.** If the off-diagonal entries of `L` are nonpositive and its diagonal
entries on `A` are at most `c`, the energy of the vector that is one on `A` is at most
`c` times the number of sites in `A`. For a grounded Laplacian with at most three doors at
each site of `A`, this is the count of doors that leave `A`, at most `3 |A|`. -/
theorem oneOn_energy_le (L : Matrix ι ι ℝ) (hoff : ∀ i j, i ≠ j → L i j ≤ 0) (A : Finset ι)
    (c : ℝ) (hdiag : ∀ i ∈ A, L i i ≤ c) : oneOn A ⬝ᵥ (L *ᵥ oneOn A) ≤ c * A.card := by
  rw [oneOn_energy]
  have hrow : ∀ i ∈ A, ∑ j ∈ A, L i j ≤ c := by
    intro i hi
    rw [← Finset.add_sum_erase A (L i) hi]
    have hrest : ∑ j ∈ A.erase i, L i j ≤ 0 :=
      Finset.sum_nonpos fun j hj => hoff i j (Finset.ne_of_mem_erase hj).symm
    linarith [hdiag i hi]
  calc ∑ i ∈ A, ∑ j ∈ A, L i j ≤ ∑ _i ∈ A, c := Finset.sum_le_sum hrow
    _ = c * A.card := by rw [Finset.sum_const, nsmul_eq_mul, mul_comm]

/-- **A single gate.** A difference `δ i` at a site whose diagonal entry is at most three gives
`(δ i)² ≤ 3 δᵀ L⁻¹ δ`. -/
theorem gap_sq_le_rangeLoss (L : Matrix ι ι ℝ) (hL : L.PosDef) (i : ι) (hdeg : L i i ≤ 3)
    (δ : ι → ℝ) : δ i ^ 2 ≤ 3 * rangeLoss L δ := by
  have hcs := sq_dotProduct_le L hL δ (oneOn {i})
  have hen : oneOn {i} ⬝ᵥ (L *ᵥ oneOn {i}) = L i i := by
    rw [oneOn_energy, Finset.sum_singleton, Finset.sum_singleton]
  rw [oneOn_dotProduct, Finset.sum_singleton, hen] at hcs
  have hR0 := rangeLoss_nonneg L hL δ
  nlinarith [mul_le_mul_of_nonneg_left hdeg hR0]

omit [DecidableEq ι] in
/-- **The variation is read at a set of gates.** If the two terminal distributions vanish at
every site outside `K`, some set `A ⊆ K` of gates carries the whole total variation distance:
`|∑_{i ∈ A} (p i - q i)|` equals it. -/
theorem exists_gate_set (K : Finset ι) (p q : Option ι → ℝ) (hp1 : ∑ x, p x = 1)
    (hq1 : ∑ x, q x = 1) (hpK : ∀ i ∉ K, p (some i) = 0) (hqK : ∀ i ∉ K, q (some i) = 0) :
    ∃ A ⊆ K, |∑ i ∈ A, gap p q i| = totalVariation p q := by
  set d : ι → ℝ := gap p q with hd
  have hdK : ∀ i ∉ K, d i = 0 := fun i hi => by rw [hd, gap, hpK i hi, hqK i hi, sub_self]
  have htot : (p none - q none) + ∑ i, d i = 0 := by
    rw [Fintype.sum_option] at hp1 hq1
    simp only [hd, gap, Finset.sum_sub_distrib]
    linarith
  have hTV : 2 * totalVariation p q = |p none - q none| + ∑ i, |d i| := by
    rw [totalVariation, Fintype.sum_option]
    simp only [hd, gap]
    ring
  have hterm : ∀ i, d i = (if 0 ≤ d i then d i else 0) + (if d i < 0 then d i else 0) ∧
      |d i| = (if 0 ≤ d i then d i else 0) - (if d i < 0 then d i else 0) := by
    intro i
    rcases le_or_gt 0 (d i) with h | h
    · rw [if_pos h, if_neg (not_lt.2 h), abs_of_nonneg h]
      constructor <;> ring
    · rw [if_neg (not_le.2 h), if_pos h, abs_of_neg h]
      constructor <;> ring
  have hsum : ∑ i, d i =
      ∑ i, (if 0 ≤ d i then d i else 0) + ∑ i, (if d i < 0 then d i else 0) := by
    rw [← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun i _ => (hterm i).1
  have habs : ∑ i, |d i| =
      ∑ i, (if 0 ≤ d i then d i else 0) - ∑ i, (if d i < 0 then d i else 0) := by
    rw [← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun i _ => (hterm i).2
  have hposK : ∑ i ∈ K.filter (fun i => 0 ≤ d i), d i =
      ∑ i, (if 0 ≤ d i then d i else 0) := by
    rw [Finset.sum_filter]
    exact Finset.sum_subset (Finset.subset_univ K) fun i _ hi => by
      rw [hdK i hi, if_pos le_rfl]
  have hnegK : ∑ i ∈ K.filter (fun i => d i < 0), d i =
      ∑ i, (if d i < 0 then d i else 0) := by
    rw [Finset.sum_filter]
    exact Finset.sum_subset (Finset.subset_univ K) fun i _ hi => by
      rw [hdK i hi, if_neg (lt_irrefl 0)]
  have hP : 0 ≤ ∑ i, (if 0 ≤ d i then d i else 0) :=
    Finset.sum_nonneg fun i _ => by
      split_ifs with h
      · exact h
      · exact le_rfl
  have hN : ∑ i, (if d i < 0 then d i else 0) ≤ 0 :=
    Finset.sum_nonpos fun i _ => by
      split_ifs with h
      · exact h.le
      · exact le_rfl
  rcases lt_or_ge (p none - q none) 0 with hn | hn
  · refine ⟨K.filter (fun i => 0 ≤ d i), Finset.filter_subset _ _, ?_⟩
    rw [hposK, abs_of_nonneg hP]
    rw [abs_of_neg hn] at hTV
    linarith
  · refine ⟨K.filter (fun i => d i < 0), Finset.filter_subset _ _, ?_⟩
    rw [hnegK, abs_of_nonpos hN]
    rw [abs_of_nonneg hn] at hTV
    linarith

/-- **The floor of the payment ruler.** Let `L` be a symmetric positive definite matrix with
nonpositive off-diagonal entries and diagonal entries at most three on the `k` engaged gates
`K`, and let two terminal distributions vanish at every site outside `K`. Then the square of
the information `I` about the sender is at most `3 k` times `ΔR = δᵀ L⁻¹ δ` for the gate
difference `δ`. -/
theorem rangeLoss_floor (L : Matrix ι ι ℝ) (hL : L.PosDef) (hoff : ∀ i j, i ≠ j → L i j ≤ 0)
    (K : Finset ι) (hdeg : ∀ i ∈ K, L i i ≤ 3) (p q : Option ι → ℝ) (hp : ∀ x, 0 ≤ p x)
    (hq : ∀ x, 0 ≤ q x) (hp1 : ∑ x, p x = 1) (hq1 : ∑ x, q x = 1)
    (hpK : ∀ i ∉ K, p (some i) = 0) (hqK : ∀ i ∉ K, q (some i) = 0) :
    senderInformation p q ^ 2 ≤ 3 * K.card * rangeLoss L (gap p q) := by
  obtain ⟨A, hAK, hA⟩ := exists_gate_set K p q hp1 hq1 hpK hqK
  have hI := senderInformation_le_totalVariation p q hp hq hp1 hq1
  have hI0 := senderInformation_nonneg p q hp hq hp1 hq1
  have hcs := sq_dotProduct_le L hL (gap p q) (oneOn A)
  have hen := oneOn_energy_le L hoff A 3 fun i hi => hdeg i (hAK hi)
  have hR0 := rangeLoss_nonneg L hL (gap p q)
  have hcard : (A.card : ℝ) ≤ K.card := by exact_mod_cast Finset.card_le_card hAK
  rw [oneOn_dotProduct] at hcs
  have hT : totalVariation p q ^ 2 = (∑ i ∈ A, gap p q i) ^ 2 := by rw [← hA, sq_abs]
  have h1 : senderInformation p q ^ 2 ≤ totalVariation p q ^ 2 := by nlinarith
  calc senderInformation p q ^ 2 ≤ totalVariation p q ^ 2 := h1
    _ = (∑ i ∈ A, gap p q i) ^ 2 := hT
    _ ≤ rangeLoss L (gap p q) * (oneOn A ⬝ᵥ (L *ᵥ oneOn A)) := hcs
    _ ≤ rangeLoss L (gap p q) * (3 * A.card) := mul_le_mul_of_nonneg_left hen hR0
    _ ≤ rangeLoss L (gap p q) * (3 * K.card) :=
        mul_le_mul_of_nonneg_left (by linarith) hR0
    _ = 3 * K.card * rangeLoss L (gap p q) := by ring

/-- **The floor, divided.** Under the hypotheses of `rangeLoss_floor`,
`ΔR ≥ I² / (3 k)`; for `k = 0` both sides are read with `x / 0 = 0`. -/
theorem rangeLoss_floor_div (L : Matrix ι ι ℝ) (hL : L.PosDef)
    (hoff : ∀ i j, i ≠ j → L i j ≤ 0) (K : Finset ι) (hdeg : ∀ i ∈ K, L i i ≤ 3)
    (p q : Option ι → ℝ) (hp : ∀ x, 0 ≤ p x) (hq : ∀ x, 0 ≤ q x) (hp1 : ∑ x, p x = 1)
    (hq1 : ∑ x, q x = 1) (hpK : ∀ i ∉ K, p (some i) = 0) (hqK : ∀ i ∉ K, q (some i) = 0) :
    senderInformation p q ^ 2 / (3 * K.card) ≤ rangeLoss L (gap p q) := by
  have h := rangeLoss_floor L hL hoff K hdeg p q hp hq hp1 hq1 hpK hqK
  rcases Nat.eq_zero_or_pos K.card with h0 | hpos
  · rw [h0, Nat.cast_zero, mul_zero, div_zero]
    exact rangeLoss_nonneg L hL _
  · have h3k : (0 : ℝ) < 3 * K.card := mul_pos (by norm_num) (by exact_mod_cast hpos)
    rw [div_le_iff₀ h3k]
    linarith

omit [DecidableEq ι] in
/-- The gate difference vanishes exactly when the two terminal distributions agree. -/
theorem gap_eq_zero_iff (p q : Option ι → ℝ) (hp1 : ∑ x, p x = 1) (hq1 : ∑ x, q x = 1) :
    gap p q = 0 ↔ p = q := by
  constructor
  · intro h
    have hs : ∀ i, p (some i) = q (some i) := fun i => by
      have := congrFun h i
      rw [gap, Pi.zero_apply, sub_eq_zero] at this
      exact this
    funext x
    cases x with
    | none =>
      rw [Fintype.sum_option] at hp1 hq1
      have : ∑ i, p (some i) = ∑ i, q (some i) := Finset.sum_congr rfl fun i _ => hs i
      linarith
    | some i => exact hs i
  · rintro rfl
    funext i
    rw [gap, Pi.zero_apply, sub_self]

/-- **The sign.** The squared range contracts, `ΔR > 0`, exactly when the two terminal
distributions differ. -/
theorem rangeLoss_pos_iff_ne (L : Matrix ι ι ℝ) (hL : L.PosDef) (p q : Option ι → ℝ)
    (hp1 : ∑ x, p x = 1) (hq1 : ∑ x, q x = 1) : 0 < rangeLoss L (gap p q) ↔ p ≠ q := by
  rw [rangeLoss_pos_iff L hL, Ne, Ne, gap_eq_zero_iff p q hp1 hq1]

/-- The squared range contracts exactly when the terminal carries information about the
sender. -/
theorem rangeLoss_pos_iff_information_pos (L : Matrix ι ι ℝ) (hL : L.PosDef)
    (p q : Option ι → ℝ) (hp : ∀ x, 0 ≤ p x) (hq : ∀ x, 0 ≤ q x) (hp1 : ∑ x, p x = 1)
    (hq1 : ∑ x, q x = 1) : 0 < rangeLoss L (gap p q) ↔ 0 < senderInformation p q := by
  rw [rangeLoss_pos_iff_ne L hL p q hp1 hq1, ne_eq,
    ← senderInformation_eq_zero_iff p q hp hq hp1 hq1]
  have h0 := senderInformation_nonneg p q hp hq hp1 hq1
  constructor
  · intro hne
    exact lt_of_le_of_ne h0 (Ne.symm hne)
  · intro hpos
    exact hpos.ne'

end Pairing

assert_no_sorry one_sub_abs_le_bitEntropy
assert_no_sorry senderInformation_le_totalVariation
assert_no_sorry senderInformation_eq_zero_iff
assert_no_sorry sq_dotProduct_le
assert_no_sorry sq_dotProduct_le_of_energy_le
assert_no_sorry oneOn_energy_le
assert_no_sorry gap_sq_le_rangeLoss
assert_no_sorry exists_gate_set
assert_no_sorry rangeLoss_floor
assert_no_sorry rangeLoss_floor_div
assert_no_sorry rangeLoss_pos_iff_ne
assert_no_sorry rangeLoss_pos_iff_information_pos

#print axioms one_sub_abs_le_bitEntropy
#print axioms senderInformation_le_totalVariation
#print axioms sq_dotProduct_le
#print axioms oneOn_energy_le
#print axioms gap_sq_le_rangeLoss
#print axioms rangeLoss_floor
#print axioms rangeLoss_floor_div
#print axioms rangeLoss_pos_iff_information_pos

end OPH.PaymentRulerFloor
