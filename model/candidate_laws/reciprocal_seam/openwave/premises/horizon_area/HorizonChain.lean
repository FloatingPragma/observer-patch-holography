/-
The proved steps of the chain for the cosmological constant on the declared Level 202 screen, and the
readbacks that would decide the horizon identification. Check from the RER root with

  (cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/premises/horizon_area/HorizonChain.lean)

The command states the chain theorem and the two readbacks and lists the axioms of every theorem below.
None depends on an axiom beyond `propext`, `Classical.choice` and `Quot.sound`.

* `level202_amplitudes_from_horizon_area`: the conclusion of the chain. Its hypotheses are the
  screen-horizon identification (`screen_horizon`, register PR-207), the de Sitter area relation
  (`deSitter_area`) and the vacuum clock (`vacuum_clock`, PR-112).
* `calibrated_level202_amplitude`, `vacuum_amplitude`: the same amplitude by the capacity route.
* `static_shell_area_readback`, `horizon_area_from_shell`, `horizon_area_enclosure`: a stationary shell
  of measured area and clock lapse gives the horizon area.
* `deSitter_diamond_double_duration`, `horizon_area_from_diamond_pair`: two waist areas at durations
  `T` and `2T` on one clock give the horizon area.
* `fixed_screen_allows_larger_horizon`: a calibrated round screen can be an interior shell of a larger
  static horizon.
* `horizon_code_area_test`: the capacity form takes the logarithm of a count of messages.
* `CapacityLaw.w_eq_neg_one_of_constN`: a constant capacity gives `w = -1`.
* `holds_iff_graph_ball`: an observer's journal at version `k` holds exactly the origins within `k`
  enrolled gateways.
-/
import ObserverPatchHolography.EinsteinBranch.ObservedSphere
import ObserverPatchHolography.EinsteinBranch.FixedCapacityWLaw
import Geometry.ObserverReceiptShells

namespace ReciprocalSeam.HorizonChain

open OPH.EinsteinBranch.ObservedSphere

#check @level202_amplitudes_from_horizon_area
#check @horizon_area_from_shell
#check @horizon_area_from_diamond_pair

end ReciprocalSeam.HorizonChain

#print axioms OPH.EinsteinBranch.ObservedSphere.observed_cells
#print axioms OPH.EinsteinBranch.ObservedSphere.level202_amplitudes_from_horizon_area
#print axioms OPH.EinsteinBranch.ObservedSphere.calibrated_level202_amplitude
#print axioms OPH.EinsteinBranch.ObservedSphere.vacuum_amplitude
#print axioms OPH.EinsteinBranch.ObservedSphere.static_shell_area_readback
#print axioms OPH.EinsteinBranch.ObservedSphere.horizon_area_from_shell
#print axioms OPH.EinsteinBranch.ObservedSphere.horizon_area_enclosure
#print axioms OPH.EinsteinBranch.ObservedSphere.deSitter_diamond_double_duration
#print axioms OPH.EinsteinBranch.ObservedSphere.horizon_area_from_diamond_pair
#print axioms OPH.EinsteinBranch.ObservedSphere.fixed_screen_allows_larger_horizon
#print axioms OPH.EinsteinBranch.ObservedSphere.horizon_code_area_test
#print axioms OPH.EinsteinBranch.ObservedSphere.present_clock_rate
#print axioms OPH.EinsteinBranch.CapacityLaw.w_eq_neg_one_of_constN
#print axioms OPH.EinsteinBranch.CapacityLaw.cpl_forced_of_constN
#print axioms OPH.ObserverReceiptShells.holds_iff_graph_ball
