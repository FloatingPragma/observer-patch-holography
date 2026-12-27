import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.LinearAlgebra.Isomorphisms
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Records belong to all: one shared algebra, two observers

WHAT IS READ.  A shared algebra `A` (a ring with a star and complex scalars).  Two observers
represent it on complex inner product spaces `E` and `F`: `π a` and `σ a` are linear maps, linear
in `a`, with vectors `Ω : E` and `Ω' : F`.  The cyclic subspace of an observer is the set of the
vectors `π a Ω` (`LinearMap.range (π.flip Ω)`), with no closure taken.

WHAT IS ASSUMED.  The maps respect products, `π (a * b) = π a ∘ π b`, and the star,
`⟪π a x, y⟫ = ⟪x, π (star a) y⟫`, and the same for `σ`.  The states of the two observers agree on
the shared algebra: `⟪Ω, π a Ω⟫ = ⟪Ω', σ a Ω'⟫` for every `a`.  That `Ω` and `Ω'` are cyclic is
not used.

WHAT IS PROVED (Proposition "Expectations belong to observers, records to all", part (b), of the
consensus paper).
* `inner_eq`: the inner products `⟪π a Ω, π b Ω⟫` and `⟪σ a Ω', σ b Ω'⟫` agree.
* `shared_unitary`: the map `π a Ω ↦ σ a Ω'` is well defined; it is a linear isometric equivalence
  between the two cyclic subspaces, and it intertwines the representations:
  `U (π a v) = σ a (U v)` for every `v` of the cyclic subspace.

The extension of the isometry to the closures of the cyclic subspaces, which the paper uses when
the spaces are infinite dimensional, is not stated here.  In finite dimension a subspace is closed,
so there the cyclic subspaces themselves are the closed ones.
-/

namespace OPH.SharedAlgebraUnitary

open scoped InnerProductSpace

variable {A : Type*} [Ring A] [StarRing A] [Algebra ℂ A]
variable {E F : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
  [NormedAddCommGroup F] [InnerProductSpace ℂ F]

/-- The inner product of two vectors of the cyclic subspace is the state of the observer on
`star a * b`. -/
theorem inner_cyclic (π : A →ₗ[ℂ] E →ₗ[ℂ] E) (hπ : ∀ a b x, π (a * b) x = π a (π b x))
    (hπs : ∀ a x y, ⟪π a x, y⟫_ℂ = ⟪x, π (star a) y⟫_ℂ) (Ω : E) (a b : A) :
    ⟪π a Ω, π b Ω⟫_ℂ = ⟪Ω, π (star a * b) Ω⟫_ℂ := by
  rw [hπs, hπ]

/-- **Agreeing states give agreeing inner products.**  If the two observers' states agree on the
shared algebra, `⟪π a Ω, π b Ω⟫ = ⟪σ a Ω', σ b Ω'⟫` for all `a` and `b`. -/
theorem inner_eq (π : A →ₗ[ℂ] E →ₗ[ℂ] E) (σ : A →ₗ[ℂ] F →ₗ[ℂ] F)
    (hπ : ∀ a b x, π (a * b) x = π a (π b x)) (hσ : ∀ a b y, σ (a * b) y = σ a (σ b y))
    (hπs : ∀ a x y, ⟪π a x, y⟫_ℂ = ⟪x, π (star a) y⟫_ℂ)
    (hσs : ∀ a x y, ⟪σ a x, y⟫_ℂ = ⟪x, σ (star a) y⟫_ℂ)
    (Ω : E) (Ω' : F) (hω : ∀ a, ⟪Ω, π a Ω⟫_ℂ = ⟪Ω', σ a Ω'⟫_ℂ) (a b : A) :
    ⟪π a Ω, π b Ω⟫_ℂ = ⟪σ a Ω', σ b Ω'⟫_ℂ := by
  rw [inner_cyclic π hπ hπs, inner_cyclic σ hσ hσs, hω]

/-- **Records belong to all.**  If two observers represent a shared algebra and their states agree
on it, the map `π a Ω ↦ σ a Ω'` is well defined and is a linear isometric equivalence `U` between
the two cyclic subspaces, and `U (π a v) = σ a (U v)` for every vector `v` of the first cyclic
subspace. -/
theorem shared_unitary (π : A →ₗ[ℂ] E →ₗ[ℂ] E) (σ : A →ₗ[ℂ] F →ₗ[ℂ] F)
    (hπ : ∀ a b x, π (a * b) x = π a (π b x)) (hσ : ∀ a b y, σ (a * b) y = σ a (σ b y))
    (hπs : ∀ a x y, ⟪π a x, y⟫_ℂ = ⟪x, π (star a) y⟫_ℂ)
    (hσs : ∀ a x y, ⟪σ a x, y⟫_ℂ = ⟪x, σ (star a) y⟫_ℂ)
    (Ω : E) (Ω' : F) (hω : ∀ a, ⟪Ω, π a Ω⟫_ℂ = ⟪Ω', σ a Ω'⟫_ℂ) :
    ∃ U : LinearMap.range (π.flip Ω) ≃ₗᵢ[ℂ] LinearMap.range (σ.flip Ω'),
      (∀ a, (U ⟨π a Ω, LinearMap.mem_range_self (π.flip Ω) a⟩ : F) = σ a Ω') ∧
      ∀ a (v : LinearMap.range (π.flip Ω)) (hv : π a v ∈ LinearMap.range (π.flip Ω)),
        (U ⟨π a v, hv⟩ : F) = σ a (U v) := by
  have same := inner_eq π σ hπ hσ hπs hσs Ω Ω' hω
  -- the two cyclic maps have the same kernel
  have hker : LinearMap.ker (π.flip Ω) = LinearMap.ker (σ.flip Ω') := by
    ext a
    simp only [LinearMap.mem_ker, LinearMap.flip_apply]
    constructor
    · intro h0
      have e := same a a
      rw [h0, inner_zero_left] at e
      exact inner_self_eq_zero.mp e.symm
    · intro h0
      have e := same a a
      rw [h0, inner_zero_left] at e
      exact inner_self_eq_zero.mp e
  let U : LinearMap.range (π.flip Ω) ≃ₗ[ℂ] LinearMap.range (σ.flip Ω') :=
    (π.flip Ω).quotKerEquivRange.symm.trans
      ((Submodule.quotEquivOfEq _ _ hker).trans (σ.flip Ω').quotKerEquivRange)
  -- the map is `π a Ω ↦ σ a Ω'`
  have hU : ∀ (a : A) (h : π.flip Ω a ∈ LinearMap.range (π.flip Ω)),
      (U ⟨π.flip Ω a, h⟩ : F) = σ.flip Ω' a := by
    intro a h
    show ((σ.flip Ω').quotKerEquivRange
      (Submodule.quotEquivOfEq _ _ hker ((π.flip Ω).quotKerEquivRange.symm ⟨π.flip Ω a, h⟩)) : F) =
        σ.flip Ω' a
    rw [LinearMap.quotKerEquivRange_symm_apply_image]
    rfl
  have hU2 : ∀ (v : LinearMap.range (π.flip Ω)) (a : A), (v : E) = π.flip Ω a →
      (U v : F) = σ.flip Ω' a := by
    intro v a hv
    have e : v = ⟨π.flip Ω a, LinearMap.mem_range_self _ a⟩ := Subtype.ext hv
    subst e
    exact hU a _
  have hnorm : ∀ v : LinearMap.range (π.flip Ω), ‖U v‖ = ‖v‖ := by
    intro v
    obtain ⟨a, ha⟩ := LinearMap.mem_range.mp v.2
    show ‖(U v : F)‖ = ‖(v : E)‖
    rw [hU2 v a ha.symm, ← ha, LinearMap.flip_apply, LinearMap.flip_apply,
      norm_eq_sqrt_re_inner (𝕜 := ℂ), norm_eq_sqrt_re_inner (𝕜 := ℂ), same]
  refine ⟨{ toLinearEquiv := U, norm_map' := hnorm }, fun a => hU a _, fun a v hv => ?_⟩
  obtain ⟨b, hb⟩ := LinearMap.mem_range.mp v.2
  rw [LinearMap.flip_apply] at hb
  show (U ⟨π a v, hv⟩ : F) = σ a (U v : F)
  have e1 : (U ⟨π a v, hv⟩ : F) = σ.flip Ω' (a * b) := by
    apply hU2
    show π a (v : E) = π (a * b) Ω
    rw [hπ, hb]
  rw [e1, hU2 v b (by rw [LinearMap.flip_apply, hb]), LinearMap.flip_apply,
    LinearMap.flip_apply, hσ]

end OPH.SharedAlgebraUnitary

assert_no_sorry OPH.SharedAlgebraUnitary.inner_cyclic
assert_no_sorry OPH.SharedAlgebraUnitary.inner_eq
assert_no_sorry OPH.SharedAlgebraUnitary.shared_unitary

#print axioms OPH.SharedAlgebraUnitary.inner_cyclic
#print axioms OPH.SharedAlgebraUnitary.inner_eq
#print axioms OPH.SharedAlgebraUnitary.shared_unitary
