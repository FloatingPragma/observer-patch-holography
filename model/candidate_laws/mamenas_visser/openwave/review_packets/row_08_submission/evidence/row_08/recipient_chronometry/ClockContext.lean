import Mathlib

namespace OPH.MamenasVisser.ClockContext

/-- A passive change of source and recipient coordinates conjugates the
    clock/transport defect; it cannot turn a nonzero defect into zero. -/
theorem coordinate_defect {R : Type*} [Ring R]
    (Hs Hr T U Ui V Vi : R) (hU : Ui*U=1) (hV : Vi*V=1) :
    (V*Hr*Vi)*(V*T*Ui)-(V*T*Ui)*(U*Hs*Ui)
      =V*(Hr*T-T*Hs)*Ui := by
  calc
    _=V*Hr*(Vi*V)*T*Ui-V*T*(Ui*U)*Hs*Ui := by noncomm_ring
    _=V*(Hr*T-T*Hs)*Ui := by rw [hU,hV]; noncomm_ring

/-- The actively corrected map intertwines when the physical correction
    intertwines the clocks and the uncorrected filter commutes with source time. -/
theorem active_correction {R : Type*} [Ring R]
    (Us Ur T C : R) (hc : Ur*C=C*Us) (ht : Us*T=T*Us) :
    Ur*(C*T)=(C*T)*Us := by
  calc
    _=(Ur*C)*T := by noncomm_ring
    _=(C*Us)*T := by rw [hc]
    _=C*(Us*T) := by noncomm_ring
    _=(C*T)*Us := by rw [ht]; noncomm_ring

/-- An actual intertwiner must keep the image of the source band invariant. -/
theorem necessary_image_band {R : Type*} [Ring R]
    (Hs Hr T P : R) (himage : P*T=T) (hinter : Hr*T=T*Hs) :
    P*(Hr*T)=Hr*T := by
  rw [hinter,←mul_assoc,himage]

end OPH.MamenasVisser.ClockContext
