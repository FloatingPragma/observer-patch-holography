import DiscreteCoulombGreen
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.CurrentAttachment

open OPH.DiscreteCoulombGreen

/-- The retained comparator's two endpoint tag means coincide with their
    arithmetic mean, irrespective of the internal polarization. -/
theorem pair_mean (p01 p10 p11 : ℝ) :
    p11+(p01+p10)/2=((p01+p11)+(p10+p11))/2 := by ring

/-- The shared native clock coupling reads the actual local tag difference.
    It is the same affine source coupling for excitation, host and standard. -/
theorem native_clock_difference (idle gain stock host : ℝ) :
    ((1-stock)*idle+stock*(idle+gain))-
    ((1-host)*idle+host*(idle+gain))=gain*(stock-host) := by ring

/-- The exact same-source tag equality is sufficient for every linear
    finite Green/current reader, not only for a local meter. -/
theorem source_zero_all_linear_readers {V W : Type*}
    [AddCommGroup V] [Module ℝ V] [AddCommGroup W] [Module ℝ W]
    (reader : V →ₗ[ℝ] W) (source host : V) (measured : source=host) :
    reader (source-host)=0 := by simp [measured]

/-- Native source equality therefore gives the zero OPH Green gradient on
    the same incidence table, with no charge-unit division required. -/
theorem same_source_green_zero (source host : Fin 12 → ℝ)
    (measured : source=host) :
    realCoboundary (greenMatrixR.mulVec (source-host))=0 := by
  simp [measured]

/-- A common occupied-sector offset cancels from every source-host meter.
    Zero does not require estimating its unit or zero separately. -/
theorem any_one_port_charge_excess (q0 q1 emitted host : ℝ)
    (same : emitted=host) :
    (q0*(1-emitted)+q1*emitted)-(q0*(1-host)+q1*host)=0 := by
  rw [same]
  ring

end OPH.MamenasVisser.CurrentAttachment
