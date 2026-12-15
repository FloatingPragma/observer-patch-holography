import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.LocalExtr.Rolle
import Mathlib.Analysis.Calculus.TangentCone.Real
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! One signed curvature comparison and two separated means. Rn and Re
are the drive variations of the orthonormal Ricci readings. d and l
are radial derivatives of D = −r² δa and λ = δlog(N/√F). The geometric
identities and the identification of the measured bands are hypotheses. -/
namespace ReciprocalSeam.OneRicci
open Set

/-- Eliminate the lapse mismatch derivative. Q is q², positive in the patch. -/
theorem contraction (r Q d l Rn Re B : ℝ) (positive : 0 < Q)
    (time : d = r^2*Rn + r^3*l)
    (radial : 2*Q*l = r*(Rn+Re)) (weight : 2*Q*B = r^2) :
    d = r^2*((1+B)*Rn+B*Re) := by
  apply mul_left_cancel₀ positive.ne'
  linear_combination Q*time + r^3/2*radial - r^2*(Rn+Re)/2*weight

/-- In a diagonal orthonormal frame with equal angular entries,
b and c are the squared radial and transverse components of the chosen
unit timelike direction. The leading diamond coefficient is proportional
to the very same contraction. -/
theorem diamond (e p t S B b c : ℝ) (trace : S = -e+p+2*t)
    (radial : b = 1/6+5*B/3) (transverse : c = 1/3) :
    6*((1+b+c)*e+b*p+c*t)-S = 10*((1+B)*e+B*p) := by
  rw [trace, radial, transverse]
  ring

/-- A single sign over the full interval suffices, in either orientation. -/
theorem one_sign {a d : ℝ} {D K : ℝ → ℝ}
    (hd : ∀ r ∈ Icc a d, HasDerivAt D (r^2 * K r) r)
    (sign : (∀ r ∈ Icc a d, 0 ≤ K r) ∨ (∀ r ∈ Icc a d, K r ≤ 0)) :
    MonotoneOn D (Icc a d) ∨ AntitoneOn D (Icc a d) := by
  have hc : ContinuousOn D (Icc a d) :=
    fun r hr => (hd r hr).continuousAt.continuousWithinAt
  rcases sign with hp | hn
  · exact Or.inl (monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc a d) hc
      (fun r hr => (hd r (interior_subset hr)).hasDerivWithinAt)
      (fun r hr => mul_nonneg (sq_nonneg r) (hp r (interior_subset hr))))
  · exact Or.inr (antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc a d) hc
      (fun r hr => (hd r (interior_subset hr)).hasDerivWithinAt)
      (fun r hr => mul_nonpos_of_nonneg_of_nonpos (sq_nonneg r) (hn r (interior_subset hr))))

/-- Finite bounds for increasing D. Supply a lower bound on the inner
mean and an upper bound on the outer mean. Negate D for the reverse case. -/
theorem gap {a b c d lo hi x : ℝ} {D : ℝ → ℝ}
    (ab : a ≤ b) (bc : b ≤ c) (cd : c ≤ d)
    (mono : MonotoneOn D (Icc a d))
    (inner : lo ≤ D b) (outer : D c ≤ hi) (hx : x ∈ Icc b c) :
    lo ≤ D x ∧ D x ≤ hi := by
  have h : x ∈ Icc a d := ⟨ab.trans hx.1, hx.2.trans cd⟩
  exact ⟨inner.trans (mono ⟨ab, bc.trans cd⟩ h hx.1),
    (mono h ⟨ab.trans bc, cd⟩ hx.2).trans outer⟩

/-- The weighted mean is μ when a primitive of w(r)(D(r)−μ)
takes the same value at both ends. For a uniform areal average of
the inward acceleration the relevant weight on D is 1/r². -/
def Band (D : ℝ → ℝ) (μ a b : ℝ) : Prop :=
  ∃ w P : ℝ → ℝ, (∀ r ∈ Icc a b, 0 < w r) ∧
    (∀ r ∈ Icc a b, HasDerivAt P (w r * (D r - μ)) r) ∧ P a = P b

private theorem hit {D : ℝ → ℝ} {μ a b : ℝ}
    (ab : a < b) (band : Band D μ a b) :
    ∃ x ∈ Ioo a b, D x = μ := by
  obtain ⟨w, P, wp, hd, ends⟩ := band
  obtain ⟨x, hx, zero⟩ := exists_hasDerivAt_eq_zero ab
    (fun r hr => (hd r hr).continuousAt.continuousWithinAt)
    ends (fun r hr => hd r (Ioo_subset_Icc_self hr))
  exact ⟨x, hx, sub_eq_zero.mp ((mul_eq_zero.mp zero).resolve_left
    (wp x (Ioo_subset_Icc_self hx)).ne')⟩

private theorem one_sided {D : ℝ → ℝ} {μ a b : ℝ}
    (ab : a < b) (band : Band D μ a b)
    (sign : (∀ x ∈ Icc a b, μ ≤ D x) ∨ (∀ x ∈ Icc a b, D x ≤ μ)) :
    ∀ x ∈ Icc a b, D x = μ := by
  obtain ⟨w, P, wp, hd, ends⟩ := band
  have eq : ∀ x ∈ Icc a b, P x = P a := by
    have hc : ContinuousOn P (Icc a b) :=
      fun r hr => (hd r hr).continuousAt.continuousWithinAt
    intro x hx
    rcases sign with hp | hn
    · have h := monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc a b) hc
        (fun r hr => (hd r (interior_subset hr)).hasDerivWithinAt)
        (fun r hr => mul_nonneg (wp r (interior_subset hr)).le
          (sub_nonneg.mpr (hp r (interior_subset hr))))
      exact le_antisymm ((h hx ⟨ab.le, le_rfl⟩ hx.2).trans ends.ge)
        (h ⟨le_rfl, ab.le⟩ hx hx.1)
    · have h := antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc a b) hc
        (fun r hr => (hd r (interior_subset hr)).hasDerivWithinAt)
        (fun r hr => mul_nonpos_of_nonneg_of_nonpos (wp r (interior_subset hr)).le
          (sub_nonpos.mpr (hn r (interior_subset hr))))
      exact le_antisymm (h ⟨le_rfl, ab.le⟩ hx hx.1)
        (ends.le.trans (h hx ⟨ab.le, le_rfl⟩ hx.2))
  intro x hx
  have hz : w x * (D x - μ) = 0 := by
    apply (uniqueDiffOn_Icc ab x hx).eq_deriv _ (hd x hx).hasDerivWithinAt
    exact (hasDerivWithinAt_const x (Icc a b) (P a)).congr_of_mem eq hx
  exact sub_eq_zero.mp ((mul_eq_zero.mp hz).resolve_left (wp x hx).ne')

private theorem increasing {D : ℝ → ℝ} {μ a b c d : ℝ}
    (ab : a < b) (bc : b ≤ c) (cd : c < d)
    (mono : MonotoneOn D (Icc a d))
    (inner : Band D μ a b) (outer : Band D μ c d) :
    ∀ x ∈ Icc a d, D x = μ := by
  obtain ⟨l, hl, vl⟩ := hit ab inner
  obtain ⟨r, hr, vr⟩ := hit cd outer
  have left : ∀ x ∈ Icc a d, x ≤ c → D x ≤ μ := by
    intro x hx xc
    exact (mono hx ⟨ab.le.trans (bc.trans hr.1.le), hr.2.le⟩
      (xc.trans hr.1.le)).trans vr.le
  have right : ∀ x ∈ Icc a d, b ≤ x → μ ≤ D x := by
    intro x hx bx
    exact vl.ge.trans (mono ⟨hl.1.le, hl.2.le.trans (bc.trans cd.le)⟩ hx
      (hl.2.le.trans bx))
  intro x hx
  rcases le_total x b with xb | bx
  · exact one_sided ab inner (Or.inr (fun y hy =>
      left y ⟨hy.1, hy.2.trans (bc.trans cd.le)⟩ (hy.2.trans bc))) x ⟨hx.1, xb⟩
  rcases le_total c x with cx | xc
  · exact one_sided cd outer (Or.inl (fun y hy =>
      right y ⟨ab.le.trans (bc.trans hy.1), hy.2⟩ (bc.trans hy.1))) x ⟨cx, hx.2⟩
  exact le_antisymm (left x hx xc) (right x hx bx)

private theorem negate {D : ℝ → ℝ} {μ a b : ℝ} (band : Band D μ a b) :
    Band (fun r => -D r) (-μ) a b := by
  obtain ⟨w, P, wp, hd, ends⟩ := band
  refine ⟨w, fun r => -P r, wp, ?_, congrArg Neg.neg ends⟩
  intro r hr
  convert (hd r hr).neg using 1
  ring

/-- For exact positive-weight means, agreement across two bands forces
the same value throughout both bands and between them. -/
theorem whole {D : ℝ → ℝ} {μ a b c d : ℝ}
    (ab : a < b) (bc : b ≤ c) (cd : c < d)
    (order : MonotoneOn D (Icc a d) ∨ AntitoneOn D (Icc a d))
    (inner : Band D μ a b) (outer : Band D μ c d) :
    ∀ x ∈ Icc a d, D x = μ := by
  rcases order with up | down
  · exact increasing ab bc cd up inner outer
  have h := increasing ab bc cd (D := fun x => -D x)
    (fun _ hx _ hy le => neg_le_neg (down hx hy le)) (negate inner) (negate outer)
  intro x hx
  exact neg_inj.mp (h x hx)

assert_no_sorry contraction
assert_no_sorry diamond
assert_no_sorry one_sign
assert_no_sorry gap
assert_no_sorry whole

end ReciprocalSeam.OneRicci
