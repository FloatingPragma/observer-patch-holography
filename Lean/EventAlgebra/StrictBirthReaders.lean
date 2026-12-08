import EventAlgebra.LuedersPhaseInstrument

set_option autoImplicit false

open scoped BigOperators Matrix Real

namespace EventAlgebra.StrictBirthReaders

/-!
# Readers of a strict birth: the echo, the phase reader and the phase gates

A strict birth of the reciprocal seam law carries a two-level code: word 0
holds the link at its reference, word 1 holds the link moved by one charge
unit.  A declared reader apparatus reads the code with two events.  The link
reader is diagonal in the two words.  The phase reader conjugates the blank
event `P` of the birth by the echo `J = 1 - (b - β)(b - β)ᴴ` of two
orthonormal vectors, `b` inside the blank event and `β` outside it.

## What is proved

* Matrices over a commutative ring with an involution.  For a vector `v` with
  `vᴴ v = 2`, the echo `1 - v vᴴ` squares to the identity
  (`echo_involution`) and is self-adjoint (`echo_conjTranspose`).  For an
  orthonormal pair `b`, `β` the echo of `b - β` exchanges the two vectors
  (`echo_swaps`).  For a self-adjoint `P` with `P b = b` and `P β = 0` the
  phase reader `J P J` equals `P - b bᴴ + β βᴴ` (`phase_reader_eq`).  Over
  the reals the star is trivial and `ᴴ` is the transpose.
* Complex matrices.  For an event `P` (a Hermitian idempotent) and an
  orthonormal pair the phase reader is an event (`phase_reader_isEvent`).
  Its Lüders channel is CPTP, and on every density matrix its Born weight
  and the Born weight of its complement sum to one (`phase_reader_lueders`).
* The two-level code.  `freshBirth` is the equal superposition of the two
  words; it is an event and a state (`freshBirth_isEvent`,
  `freshBirth_isState`).  The link reader `linkWord0` reads word 0
  (`linkWord0_isEvent`).  On the code the phase reader is declared as the
  projector onto the fresh birth.  A fresh birth reads `1/2, 1/2` on the
  link and `1, 0` on the phase (`fresh_birth_reads`).  The phase gate of
  angle `θ` is `diag(1, exp(iθ))`, and `k` gates compose to one gate of
  angle `kθ` (`phaseGate_pow`).  After `k` gates of angle `π/4` the phase
  reader reads `cos²(kπ/8) = (1 + cos(kπ/4))/2` (`phase_gate_prob`).

## Declared inputs

The reader apparatus is a declared instrument of the construction: the blank
event, the pair `b`, `β`, the restriction of the phase reader to the
two-level code and the phase gate enter this module as inputs.  The released
kernel of the reciprocal seam law runs none of these operations.

## What is not proved

The module contains no sphere.  The census of strict births on the spheres
and the certification of the readers on each orientation are run results of
the collider.  The three-read tree has no theorem in this module.

## Axiom audit

Every public declaration ends with a `#print axioms` line.  The expected
output is `[propext, Classical.choice, Quot.sound]` or a subset of it.
-/

open Matrix
open OPH.Dynamics (CMat IsCPTP)

noncomputable section

section General

variable {ι R : Type*} [Fintype ι] [DecidableEq ι] [CommRing R] [StarRing R]

/-- The echo of a vector `v`: the matrix `1 - v vᴴ`. -/
def echo (v : ι → R) : Matrix ι ι R :=
  1 - vecMulVec v (star v)

/-- The echo applied to a vector `w` subtracts `(vᴴ w) v`. -/
theorem echo_mulVec (v w : ι → R) :
    echo v *ᵥ w = w - (star v ⬝ᵥ w) • v := by
  rw [echo, sub_mulVec, one_mulVec, vecMulVec_mulVec, op_smul_eq_smul]

omit [Fintype ι] in
/-- The echo is self-adjoint. -/
theorem echo_conjTranspose (v : ι → R) : (echo v)ᴴ = echo v := by
  rw [echo, conjTranspose_sub, conjTranspose_one, conjTranspose_vecMulVec, star_star]

/-- **Echo involution.**  If `vᴴ v = 2`, the echo `1 - v vᴴ` squares to the
identity. -/
theorem echo_involution (v : ι → R) (hv : star v ⬝ᵥ v = 2) :
    echo v * echo v = 1 := by
  have hsq : vecMulVec v (star v) * vecMulVec v (star v) =
      (2 : R) • vecMulVec v (star v) := by
    rw [vecMulVec_mul_vecMulVec, hv, vecMulVec_smul]
  simp only [echo, sub_mul, mul_sub, one_mul, mul_one, hsq, two_smul]
  abel

/-- Two orthonormal vectors `b` and `β`. -/
structure OrthonormalPair (b β : ι → R) : Prop where
  norm_left : star b ⬝ᵥ b = 1
  norm_right : star β ⬝ᵥ β = 1
  orthogonal : star b ⬝ᵥ β = 0

omit [DecidableEq ι] in
/-- Orthogonality read in the other order. -/
theorem OrthonormalPair.orthogonal' {b β : ι → R} (hp : OrthonormalPair b β) :
    star β ⬝ᵥ b = 0 := by
  rw [star_dotProduct, hp.orthogonal, star_zero]

omit [DecidableEq ι] in
/-- The difference of an orthonormal pair has squared norm two. -/
theorem OrthonormalPair.diff_norm {b β : ι → R} (hp : OrthonormalPair b β) :
    star (b - β) ⬝ᵥ (b - β) = 2 := by
  rw [star_sub, sub_dotProduct, dotProduct_sub, dotProduct_sub, hp.norm_left,
    hp.norm_right, hp.orthogonal, hp.orthogonal']
  norm_num

/-- **Echo swap.**  The echo of `b - β` exchanges the two vectors of an
orthonormal pair. -/
theorem echo_swaps {b β : ι → R} (hp : OrthonormalPair b β) :
    echo (b - β) *ᵥ b = β ∧ echo (b - β) *ᵥ β = b := by
  have h1 : star (b - β) ⬝ᵥ b = 1 := by
    rw [star_sub, sub_dotProduct, hp.norm_left, hp.orthogonal', sub_zero]
  have h2 : star (b - β) ⬝ᵥ β = -1 := by
    rw [star_sub, sub_dotProduct, hp.orthogonal, hp.norm_right, zero_sub]
  refine ⟨?_, ?_⟩
  · rw [echo_mulVec, h1, one_smul]
    abel
  · rw [echo_mulVec, h2, neg_smul, one_smul]
    abel

/-- The phase reader of a blank event `P` and a pair `b`, `β`: the blank
event conjugated by the echo of `b - β`. -/
def phaseReader (P : Matrix ι ι R) (b β : ι → R) : Matrix ι ι R :=
  echo (b - β) * P * echo (b - β)

/-- **Phase reader.**  For a self-adjoint `P` with `P b = b` and `P β = 0`
and an orthonormal pair `b`, `β`, the phase reader is
`P - b bᴴ + β βᴴ`. -/
theorem phase_reader_eq {P : Matrix ι ι R} {b β : ι → R} (hP : Pᴴ = P)
    (hp : OrthonormalPair b β) (hPb : P *ᵥ b = b) (hPβ : P *ᵥ β = 0) :
    phaseReader P b β = P - vecMulVec b (star b) + vecMulVec β (star β) := by
  have hPu : P *ᵥ (b - β) = b := by rw [mulVec_sub, hPb, hPβ, sub_zero]
  have huP : star (b - β) ᵥ* P = star b := by
    conv_lhs => rw [← hP]
    rw [← star_mulVec, hPu]
  have hub : star b ⬝ᵥ (b - β) = 1 := by
    rw [dotProduct_sub, hp.norm_left, hp.orthogonal, sub_zero]
  have hPX : P * vecMulVec (b - β) (star (b - β)) = vecMulVec b (star (b - β)) := by
    rw [mul_vecMulVec, hPu]
  have hXP : vecMulVec (b - β) (star (b - β)) * P = vecMulVec (b - β) (star b) := by
    rw [vecMulVec_mul, huP]
  have hXPX : vecMulVec (b - β) (star b) * vecMulVec (b - β) (star (b - β)) =
      vecMulVec (b - β) (star (b - β)) := by
    rw [vecMulVec_mul_vecMulVec, hub, one_smul]
  have hJPJ : phaseReader P b β = P - vecMulVec (b - β) (star b) -
      (vecMulVec b (star (b - β)) - vecMulVec (b - β) (star (b - β))) := by
    simp only [phaseReader, echo, sub_mul, mul_sub, one_mul, mul_one, hPX, hXP, hXPX]
  rw [hJPJ]
  simp only [star_sub, sub_vecMulVec, vecMulVec_sub]
  abel

end General

/-! ## Complex matrices: the phase reader is an event with a Lüders channel -/

section Complex

variable {n : ℕ}

/-- **Phase reader event.**  For an event `P` and an orthonormal pair the
phase reader is an event. -/
theorem phase_reader_isEvent {P : CMat n} {b β : Fin n → ℂ} (hP : IsEvent P)
    (hp : OrthonormalPair b β) : IsEvent (phaseReader P b β) := by
  have hJ : echo (b - β) * echo (b - β) = 1 := echo_involution _ hp.diff_norm
  have hJh : (echo (b - β))ᴴ = echo (b - β) := echo_conjTranspose _
  refine ⟨?_, ?_⟩
  · show (echo (b - β) * P * echo (b - β))ᴴ = echo (b - β) * P * echo (b - β)
    rw [conjTranspose_mul, conjTranspose_mul, hJh, hP.1.eq, mul_assoc]
  · show echo (b - β) * P * echo (b - β) * (echo (b - β) * P * echo (b - β)) =
      echo (b - β) * P * echo (b - β)
    calc echo (b - β) * P * echo (b - β) * (echo (b - β) * P * echo (b - β))
        = echo (b - β) * P * (echo (b - β) * echo (b - β)) * P * echo (b - β) := by
          simp only [mul_assoc]
      _ = echo (b - β) * (P * P) * echo (b - β) := by
          rw [hJ, mul_one, mul_assoc (echo (b - β)) P P]
      _ = echo (b - β) * P * echo (b - β) := by rw [hP.2]

/-- **Born and Lüders rules for the phase reader.**  The summed Lüders
channel of the phase reader is CPTP, and on every density matrix the Born
weights of the phase reader and of its complement sum to one. -/
theorem phase_reader_lueders {P : CMat n} {b β : Fin n → ℂ} (hP : IsEvent P)
    (hp : OrthonormalPair b β) :
    IsCPTP (luedersChannel (phaseReader P b β)) ∧
      ∀ ρ : CMat n, IsState ρ →
        bornWeight ρ (phaseReader P b β) + bornWeight ρ (1 - phaseReader P b β) = 1 := by
  refine ⟨luedersChannel_isCPTP (phase_reader_isEvent hP hp), fun ρ hρ => ?_⟩
  rw [bornWeight_add_compl, hρ.2]

end Complex

/-! ## The two-level code of a strict birth -/

/-- The fresh birth on the two-level code: the equal superposition of word 0
and word 1.  On the code the phase reader is declared as the projector onto
this vector, so the same matrix serves as the state and as the phase
event. -/
def freshBirth : CMat 2 :=
  !![1 / 2, 1 / 2; 1 / 2, 1 / 2]

/-- The link reader of word 0 on the two-level code. -/
def linkWord0 : CMat 2 :=
  !![1, 0; 0, 0]

/-- The phase gate of angle `θ` on the two-level code: `diag(1, exp(iθ))`. -/
def phaseGate (θ : ℝ) : CMat 2 :=
  diagonal ![1, Complex.exp (θ * Complex.I)]

/-- The fresh birth is an event. -/
theorem freshBirth_isEvent : IsEvent freshBirth := by
  refine ⟨?_, ?_⟩
  · ext i j
    fin_cases i <;> fin_cases j <;> simp [freshBirth, conjTranspose_apply]
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [freshBirth, Matrix.mul_apply, Fin.sum_univ_two] <;> norm_num

/-- The fresh birth is a state. -/
theorem freshBirth_isState : IsState freshBirth := by
  refine ⟨freshBirth_isEvent.posSemidef, ?_⟩
  simp [freshBirth, Matrix.trace_fin_two]
  norm_num

/-- The link reader of word 0 is an event. -/
theorem linkWord0_isEvent : IsEvent linkWord0 := by
  refine ⟨?_, ?_⟩
  · ext i j
    fin_cases i <;> fin_cases j <;> simp [linkWord0, conjTranspose_apply]
  · ext i j
    fin_cases i <;> fin_cases j <;> simp [linkWord0, Matrix.mul_apply, Fin.sum_univ_two]

/-- **Fresh birth readings.**  A fresh birth reads `1/2, 1/2` on the link and
`1, 0` on the phase. -/
theorem fresh_birth_reads :
    bornWeight freshBirth linkWord0 = 1 / 2 ∧
      bornWeight freshBirth (1 - linkWord0) = 1 / 2 ∧
      bornWeight freshBirth freshBirth = 1 ∧
      bornWeight freshBirth (1 - freshBirth) = 0 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;>
    simp [bornWeight, freshBirth, linkWord0, Matrix.trace_fin_two, vecMul, dotProduct,
      Fin.sum_univ_two, Matrix.one_apply] <;> norm_num

/-- `k` phase gates of angle `θ` compose to one gate of angle `kθ`. -/
theorem phaseGate_pow (θ : ℝ) (k : ℕ) : phaseGate θ ^ k = phaseGate (k * θ) := by
  rw [phaseGate, phaseGate, diagonal_pow]
  congr 1
  ext i
  fin_cases i
  · simp
  · show Complex.exp (θ * Complex.I) ^ k = Complex.exp ((k * θ : ℝ) * Complex.I)
    rw [← Complex.exp_nat_mul]
    push_cast
    ring_nf

/-- The phase reading after one gate of angle `φ` on a fresh birth. -/
theorem bornWeight_phaseGate (φ : ℝ) :
    bornWeight (phaseGate φ * freshBirth * (phaseGate φ)ᴴ) freshBirth =
      (((1 + Real.cos φ) / 2 : ℝ) : ℂ) := by
  have hexp : Complex.exp (φ * Complex.I) = Real.cos φ + Real.sin φ * Complex.I := by
    rw [Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin]
  have hcs := Real.sin_sq_add_cos_sq φ
  rw [phaseGate, hexp]
  generalize Real.cos φ = c at hcs ⊢
  generalize Real.sin φ = s at hcs ⊢
  apply Complex.ext <;>
    simp [bornWeight, freshBirth, Matrix.trace_fin_two, Matrix.mul_apply, Fin.sum_univ_two,
      diagonal_apply] <;>
    nlinarith [hcs]

/-- **Phase gates.**  After `k` gates of angle `π/4` on a fresh birth the
phase reader reads `cos²(kπ/8)`, which equals `(1 + cos(kπ/4))/2`. -/
theorem phase_gate_prob (k : ℕ) :
    bornWeight (phaseGate (π / 4) ^ k * freshBirth * (phaseGate (π / 4) ^ k)ᴴ)
        freshBirth = ((Real.cos (k * π / 8) ^ 2 : ℝ) : ℂ) ∧
      Real.cos (k * π / 8) ^ 2 = (1 + Real.cos (k * π / 4)) / 2 := by
  have hcos : Real.cos (k * π / 8) ^ 2 = (1 + Real.cos (k * π / 4)) / 2 := by
    rw [Real.cos_sq]
    have h2 : 2 * ((k : ℝ) * π / 8) = k * π / 4 := by ring
    rw [h2]
    ring
  refine ⟨?_, hcos⟩
  have hk : (k : ℝ) * (π / 4) = k * π / 4 := by ring
  rw [phaseGate_pow, bornWeight_phaseGate, hk, hcos]

end

#print axioms EventAlgebra.StrictBirthReaders.echo
#print axioms EventAlgebra.StrictBirthReaders.echo_mulVec
#print axioms EventAlgebra.StrictBirthReaders.echo_conjTranspose
#print axioms EventAlgebra.StrictBirthReaders.echo_involution
#print axioms EventAlgebra.StrictBirthReaders.OrthonormalPair
#print axioms EventAlgebra.StrictBirthReaders.OrthonormalPair.orthogonal'
#print axioms EventAlgebra.StrictBirthReaders.OrthonormalPair.diff_norm
#print axioms EventAlgebra.StrictBirthReaders.echo_swaps
#print axioms EventAlgebra.StrictBirthReaders.phaseReader
#print axioms EventAlgebra.StrictBirthReaders.phase_reader_eq
#print axioms EventAlgebra.StrictBirthReaders.phase_reader_isEvent
#print axioms EventAlgebra.StrictBirthReaders.phase_reader_lueders
#print axioms EventAlgebra.StrictBirthReaders.freshBirth
#print axioms EventAlgebra.StrictBirthReaders.linkWord0
#print axioms EventAlgebra.StrictBirthReaders.phaseGate
#print axioms EventAlgebra.StrictBirthReaders.freshBirth_isEvent
#print axioms EventAlgebra.StrictBirthReaders.freshBirth_isState
#print axioms EventAlgebra.StrictBirthReaders.linkWord0_isEvent
#print axioms EventAlgebra.StrictBirthReaders.fresh_birth_reads
#print axioms EventAlgebra.StrictBirthReaders.phaseGate_pow
#print axioms EventAlgebra.StrictBirthReaders.bornWeight_phaseGate
#print axioms EventAlgebra.StrictBirthReaders.phase_gate_prob

end EventAlgebra.StrictBirthReaders
