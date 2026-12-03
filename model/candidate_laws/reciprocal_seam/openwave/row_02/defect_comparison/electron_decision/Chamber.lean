import Mathlib

/-! Exact twelve-port chamber and its native stock-permutation control.
The doubled generator has integral entries. Each seam adds 16 times the
incident amplitude for load contrast and one difference for exchange.
The exterior lemma applies to additional one-stock vacant seams whose two
endpoint amplitudes vanish. -/

namespace ReciprocalSeam.ElectronChamber

abbrev Port := Fin 12

def edges : List (Port × Port) :=
  [(0,1),(0,5),(0,7),(0,10),(0,11),(1,5),(1,7),(1,8),(1,9),(2,3),
   (2,4),(2,6),(2,10),(2,11),(3,4),(3,6),(3,8),(3,9),(4,5),(4,9),
   (4,11),(5,9),(5,11),(6,7),(6,8),(6,10),(7,8),(7,10),(8,9),(10,11)]

def ray : Port → ℤ := ![0,0,0,0,-1,2,2,-1,0,-1,-1,0]

def doubledSeam {V : Type*} [DecidableEq V] (x : V → ℤ) (e : V × V) (p : V) : ℤ :=
  if p = e.1 then 17 * x e.1 - x e.2
  else if p = e.2 then 17 * x e.2 - x e.1 else 0

theorem chamber_frequency :
    ∀ p : Port, (edges.map (fun e => doubledSeam ray e p)).sum = 2 * 43 * ray p := by
  decide

theorem gateway_records : ray 0 = 0 ∧ ray 2 = 0 ∧ ray 8 = 0 := by decide

/-- Opened seams with two zero amplitudes cannot alter any output column
of this vector, including the readings outside its chamber. -/
theorem vacant_attachment {V : Type*} [DecidableEq V] (x : V → ℤ) (es : List (V × V))
    (p : V) (dark : ∀ e ∈ es, x e.1 = 0 ∧ x e.2 = 0) :
    (es.map (fun e => doubledSeam x e p)).sum = 0 := by
  induction es with
  | nil => rfl
  | cons e es ih =>
    obtain ⟨ha, hb⟩ := dark e (by simp)
    have tail := ih (fun f hf => dark f (by simp [hf]))
    change doubledSeam x e p + (es.map (fun f => doubledSeam x f p)).sum = 0
    rw [tail]
    simp [doubledSeam, ha, hb]

def thirdTurn : Port → Port := ![2,11,8,1,9,4,7,10,0,5,6,3]
theorem full_native_turn : ∀ p, thirdTurn (thirdTurn (thirdTurn p)) = p := by decide

/-- A port reader dark on the verified chamber eigenvector is dark at
every free exposure. The parameter z may in particular equal −i t. -/
theorem remote_amplitude {X : Type*} [NormedAddCommGroup X] [NormedSpace ℂ X]
    [CompleteSpace X] (H : X →L[ℂ] X) (read : X →L[ℂ] ℂ) (x : X) (z : ℂ)
    (mode : H x = (43 : ℂ) • x) (dark : read x = 0) :
    read ((NormedSpace.exp (z • H)) x) = 0 := by
  have powers (n : ℕ) : (((z • H)^n) x) = (z * 43)^n • x := by
    induction n with
    | zero => simp
    | succ n ih =>
      rw [pow_succ', ContinuousLinearMap.mul_apply, ContinuousLinearMap.smul_apply,
          ih, map_smul, mode, smul_smul, smul_smul, pow_succ']
      congr 1
      ring
  let R := read.comp ((ContinuousLinearMap.apply ℂ X) x)
  change R (NormedSpace.exp (z • H)) = 0
  rw [NormedSpace.exp_eq_tsum ℂ, R.map_tsum (NormedSpace.expSeries_summable' (𝕂 := ℂ) (z • H))]
  rw [← tsum_zero (β := ℕ) (α := ℂ)]
  apply tsum_congr
  intro n
  simp only [map_smul]
  change _ • read (((z • H)^n) x) = 0
  rw [powers, map_smul, dark]
  simp

end ReciprocalSeam.ElectronChamber
