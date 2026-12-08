import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Ring

/-! Selective exchange-parity readout on four dressed one-charge words, in the order
C,A,B,D. The Python replay checks the identification with native stocks and electric
flux. This theorem assumes the coherent half exposures and an ideal two-outcome
projection onto the sides of the central link. -/

namespace ReciprocalSeam.ExchangeParity

noncomputable section

@[ext] structure Four where
  c : ℂ
  a : ℂ
  b : ℂ
  d : ℂ

def source (x y : ℂ) : Four := ⟨0, x, y, 0⟩

def swapCA (w : Four) : Four := ⟨w.a, w.c, w.b, w.d⟩
def swapAB (w : Four) : Four := ⟨w.c, w.b, w.a, w.d⟩

/-- One output of P_even + z P_odd, where z = i for a half exposure
and z = −i for its adjoint. -/
def mix (z x y : ℂ) : ℂ := (x + y + z * (x - y)) / 2

def halfCA (z : ℂ) (w : Four) : Four :=
  ⟨mix z w.c w.a, mix z w.a w.c, w.b, w.d⟩

def halfBD (z : ℂ) (w : Four) : Four :=
  ⟨w.c, w.a, mix z w.b w.d, mix z w.d w.b⟩

def route (w : Four) : Four :=
  w |> halfCA Complex.I |> halfBD Complex.I |> swapAB
    |> halfBD (-Complex.I) |> halfCA (-Complex.I) |> swapCA |> swapAB |> swapCA

def undo (w : Four) : Four :=
  w |> swapCA |> swapAB |> swapCA |> halfCA Complex.I |> halfBD Complex.I
    |> swapAB |> halfBD (-Complex.I) |> halfCA (-Complex.I)

def leftRead (w : Four) : Four := ⟨w.c, w.a, 0, 0⟩
def rightRead (w : Four) : Four := ⟨0, 0, w.b, w.d⟩

private theorem route_source (x y : ℂ) :
    route (source x y) =
      ⟨(x+y)/2, (x+y)/2, -Complex.I*((x-y)/2), Complex.I*((x-y)/2)⟩ := by
  apply Four.ext <;> apply Complex.ext <;>
    simp [route, source, halfCA, halfBD, swapCA, swapAB, mix, Complex.mul_re, Complex.mul_im,
      Complex.div_ofNat_re, Complex.div_ofNat_im] <;> ring

private theorem undo_left (t : ℂ) : undo ⟨t,t,0,0⟩ = source t t := by
  apply Four.ext <;> apply Complex.ext <;>
    simp [undo, source, halfCA, halfBD, swapCA, swapAB, mix, Complex.mul_re, Complex.mul_im,
      Complex.div_ofNat_re, Complex.div_ofNat_im] <;> ring

private theorem undo_right (t : ℂ) :
    undo ⟨0,0,-Complex.I*t,Complex.I*t⟩ = source t (-t) := by
  apply Four.ext <;> apply Complex.ext <;>
    simp [undo, source, halfCA, halfBD, swapCA, swapAB, mix, Complex.mul_re, Complex.mul_im,
      Complex.div_ofNat_re, Complex.div_ofNat_im] <;> ring

/-- After routing, recording the left half and undoing, the source amplitudes
are exactly the unnormalised even component and both spectator amplitudes vanish. -/
theorem selective_even (x y : ℂ) :
    undo (leftRead (route (source x y))) = source ((x+y)/2) ((x+y)/2) := by
  rw [route_source]
  exact undo_left _

/-- Recording the right half preserves the full odd component on the same
dressed source words, including its relative phase. -/
theorem selective_odd (x y : ℂ) :
    undo (rightRead (route (source x y))) = source ((x-y)/2) (-((x-y)/2)) := by
  rw [route_source]
  exact undo_right _

end

end ReciprocalSeam.ExchangeParity
