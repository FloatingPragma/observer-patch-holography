"""Serve the observer atlas and its cited research records on loopback."""
import argparse
import hashlib
import json
from collections import Counter
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlsplit

from model.candidate_laws.mamenas_visser.candidate import port_vectors
from model.candidate_laws.mamenas_visser.openwave.observer_metrology import STUDIES
from . import planning
from model.executable_model import cell, rotations

HERE = Path(__file__).resolve().parent
OPENWAVE = HERE.parent
REVIEW_PACKETS = OPENWAVE / "review_packets"
LAW = OPENWAVE.parent
MODEL = LAW.parents[1]
RER = MODEL.parent
EXPERIMENTS = MODEL / "experiments"
DEFECTS = EXPERIMENTS / "mamenas_visser_defect_catalogue"
FORMATION = EXPERIMENTS / "mamenas_visser_formation"
FAMILY = EXPERIMENTS / "mamenas_visser_family_measurements"
FAMILY_FOLDERS = {"Gauge bosons": "gauge_bosons", "Scalar boson": "scalar_boson",
                  "Charged leptons": "charged_leptons", "Active neutrinos": "neutrinos",
                  "Quarks": "quarks", "Composite nucleons": "nucleons"}
PARTICLE = DEFECTS / "particle_search"
OBSERVER = DEFECTS / "observer_catalogue"
SOURCES = {
    "independent_post_echo_field": ("Read the restored lender with a fresh probe outside the echo", OPENWAVE / "row_02/independent_post_echo_field/README.md"),
    "matched_bridge_phase_residual": ("Compare both marked limbs against their matched neutral routes", OPENWAVE / "row_22/matched_bridge_phase_residual/README.md"),
    "shared_current_pointer": ("Recover the shared current by joining two local tags and phase records", OPENWAVE / "row_20/shared_current_pointer/README.md"),
    "product_time_transfer": ("Test two clock conversions on all archived centre windows", OPENWAVE / "row_24/product_time_transfer/README.md"),
    "collective_block_clocks": ("Compare collective marked and two-clear clocks on the same release", OPENWAVE / "row_24/collective_block_clocks/README.md"),
    "source_echo_scalar": ("Echo the lender contour and read the source, scratch and refund", OPENWAVE / "row_02/source_echo_scalar/README.md"),
    "bridge_material_holonomy": ("Compare both cyclic return phases with separate bridge work meters", OPENWAVE / "row_22/bridge_material_holonomy/README.md"),
    "live_comparison_specimen": ("Compare the implemented material exchange with a phase-sensitive joint read", OPENWAVE / "row_20/live_comparison_specimen/README.md"),
    "native_material_sink": ("Test the complete enrolled material rotor channel for controller heat", OPENWAVE / "gravity_geometry/row26_stationarity/native_material_sink/README.md"),
    "held_oriented_lender_source": ("Hold an oriented neighbour while conjugating only the lender probe", OPENWAVE / "row_02/held_oriented_lender_source/README.md"),
    "native_coherent_sector_bridge": ("Read the transported neutral orientation on an unchanged marked sector", OPENWAVE / "row_22/native_coherent_sector_bridge/README.md"),
    "native_phase_reference": ("Audit the native comparison interface against an independent material return", OPENWAVE / "row_20/native_phase_reference/README.md"),
    "independent_native_gap_pairs": ("Join the signed daughter and two clear pickups with independent native gap clocks", OPENWAVE / "row_24/independent_native_gap_pairs/README.md"),
    "fresh_native_contour": ("Compare fresh native closed contours with conjugate probes", OPENWAVE / "row_02/fresh_native_contour/README.md"),
    "native_nonreal_material_contact": ("Join a transported circular emission to the fixed-work colour contact", OPENWAVE / "row_22/native_nonreal_material_contact/README.md"),
    "before_sign_current": ("Measure a precommit current with the same endpoint energy and dwell records", OPENWAVE / "row_20/before_sign_current/README.md"),
    "refresh_cycle_ledger": ("Meter complete controller register cycles on separately ranged strain", OPENWAVE / "gravity_geometry/row26_stationarity/refresh_cycle_ledger/README.md"),
    "unbiased_lender_field": ("Read the unmodified lender tapes with the fixed handed aperture", OPENWAVE / "row_02/unbiased_lender_field/README.md"),
    "material_native_centre": ("Test a material-selective native contact on the four-debit code", OPENWAVE / "row_22/material_native_centre/README.md"),
    "joint_current_aperture": ("Join signed current, endpoint energy and delay after native comparison", OPENWAVE / "row_20/joint_current_aperture/README.md"),
    "two_socket_cascade": ("Test separate product counts on two addressed source sockets", OPENWAVE / "row_24/two_socket_cascade/README.md"),
    "native_handed_field": ("Read the lender polarity with retained native signs", OPENWAVE / "row_02/native_handed_field/README.md"),
    "native_centre_composition": ("Test independently stopped half-orders and return commutators against both cubic phases", OPENWAVE / "row_22/native_centre_composition/README.md"),
    "retained_boundary_delay": ("Measure native retained delivery on a common marked clock", OPENWAVE / "row_20/retained_boundary_delay/README.md"),
    "controller_record_custody": ("Recover the retained comparison from its separately addressed peer tape", OPENWAVE / "gravity_geometry/row26_stationarity/controller_record_custody/README.md"),
    "lender_field_ledger": ("Compare signed lender fields, midpoint work and refund on the same loans", OPENWAVE / "row_02/lender_field_ledger/README.md"),
    "exact_centre_echo": ("Test both exact cubic phases on all archived two-copy prefix pairs", OPENWAVE / "row_22/exact_centre_echo/README.md"),
    "delayed_field_apertures": ("Read signed source loss and far field work at held later apertures", OPENWAVE / "row_20/delayed_field_apertures/README.md"),
    "individual_outlet_aperture": ("Count neutral inputs separately from the two timed heat pickups", OPENWAVE / "row_24/individual_outlet_aperture/README.md"),
    "native_lender_calibration": ("Enroll archival charge lenders and clock their refunds", OPENWAVE / "row_02/native_lender_calibration/README.md"),
    "work_compatible_centre": ("Read a degenerate two-copy echo with the four debit records resolved", OPENWAVE / "row_22/work_compatible_centre/README.md"),
    "native_field_aperture": ("Hold live comparison words fixed and test field work at both ranges", OPENWAVE / "row_20/native_field_aperture/README.md"),
    "controller_word_refresh": ("Meter export and thermal erase of the same archived controller words", OPENWAVE / "gravity_geometry/row26_stationarity/controller_word_refresh/README.md"),
    "same_cycle_charge_standard": ("Meter the lender's population and the signed charge cycle together", OPENWAVE / "row_02/same_cycle_charge_standard/README.md"),
    "collective_native_centre": ("Read the two collective circular eigenphases and their work records", OPENWAVE / "row_22/collective_native_centre/README.md"),
    "source_removed_field": ("Compare formed-source work with paired and split fields at fixed word", OPENWAVE / "row_20/source_removed_field/README.md"),
    "selector_coherence": ("Transport the original selector and measure neutral coherence", OPENWAVE / "row_24/selector_coherence/README.md"),
    "charge_sector_floor": ("Read the signed cold placement gap and test a reversible work conversion", OPENWAVE / "row_02/charge_sector_floor/README.md"),
    "protected_native_centre": ("Check the protected phase reference through an untouched local bypass", OPENWAVE / "row_22/protected_native_centre/README.md"),
    "coherent_gateway_history": ("Compare coherent gateway work before and after source removal", OPENWAVE / "row_20/coherent_gateway_history/README.md"),
    "native_refresh_work": ("Meter material and reservoir work on the archived centre turns", OPENWAVE / "gravity_geometry/row26_stationarity/native_refresh_work/README.md"),
    "native_cut_calorimetry": ("Weigh native returned orbitals at the held preparation cut", OPENWAVE / "row_02/native_cut_calorimetry/README.md"),
    "local_centre_witness": ("Read the sensing phase locally before the routing comparison", OPENWAVE / "row_22/local_centre_witness/README.md"),
    "formed_source_work": ("Audit the actual formed source and energy-matched receivers", OPENWAVE / "row_20/formed_source_work/README.md"),
    "original_daughter_carrier": ("Follow the original circular carrier and its neutral heat", OPENWAVE / "row_24/original_daughter_carrier/README.md"),
    "closed_return_cycle": ("Meter forward work and refunds through a closed split-return cycle", OPENWAVE / "row_02/closed_return_cycle/README.md"),
    "referenced_colour_work": ("Calibrate the ternary centre reading with independent work meters", OPENWAVE / "row_22/referenced_colour_work/README.md"),
    "phase_even_work_pickup": ("Compare hot and cold source work at two archived pickup ranges", OPENWAVE / "row_20/phase_even_work_pickup/README.md"),
    "ranged_strain_work": ("Read complete supplied work on independently clocked strain arms", OPENWAVE / "gravity_geometry/row26_stationarity/ranged_strain_work/README.md"),
    "native_split_return": ("Enroll the native return slots and compare recorded electric work", OPENWAVE / "row_02/native_split_return/README.md"),
    "resolved_work_history": ("Resolve the paired drive debit with two independent work records", OPENWAVE / "row_22/resolved_work_history/README.md"),
    "ordinary_loop_pickup": ("Check local work from an ordinary loop before endpoint reports", OPENWAVE / "row_20/ordinary_loop_pickup/README.md"),
    "daughter_reservoir": ("Join timed daughter flux with neutral heat from one parent", OPENWAVE / "row_24/daughter_reservoir/README.md"),
    "compensator_field": ("Calibrate compensating electric work at both return placements", OPENWAVE / "row_02/compensator_field/README.md"),
    "held_drive_work": ("Meter the held pair's drive and compare a supplied shared interaction", OPENWAVE / "row_22/held_drive_work/README.md"),
    "local_work_pickup": ("Test a local work decoder before either endpoint reports", OPENWAVE / "row_20/local_work_pickup/README.md"),
    "word_matched_work": ("Compare independently metered work on word-matched volume arms", OPENWAVE / "gravity_geometry/row26_stationarity/word_matched_work/README.md"),
    "compensated_pair": ("Compare connected phase on two independent reference placements", OPENWAVE / "row_02/compensated_pair/README.md"),
    "coincidence_receiver": ("Compare a two-ended receiver with a local interior key read", OPENWAVE / "row_20/coincidence_receiver/README.md"),
    "held_work": ("Compare held-pair work, two-end covariance and cold relaxation", OPENWAVE / "row_22/held_work/README.md"),
    "committed_bond_current": ("Compare a two-stock tag with two signed boundary counters", OPENWAVE / "row_24/committed_bond_current/README.md"),
    "reversible_charging": ("Measure reversible charging across inventories", OPENWAVE / "row_02/reversible_charging/README.md"),
    "ranged_extraction": ("Compare native extraction at two keyed pair separations", OPENWAVE / "row_22/ranged_extraction/README.md"),
    "relay_cut": ("Test for a keyed return with intermediate surface relays disabled", OPENWAVE / "row_20/relay_cut/README.md"),
    "controller_volume": ("Meter all-start controller flags and compare two volume clocks", OPENWAVE / "gravity_geometry/row26_stationarity/controller_volume/README.md"),
    "smart_batch": ("Smart route first batch", HERE / "smart_batch/README.md"),
    "current_coincidence": ("Charged-family and neutral-mode coincidences", OPENWAVE / "row_24/current_coincidence/README.md"),
    "held_current_release": ("Charge and emitted-line records on held sphere donors", OPENWAVE / "row_24/current_coincidence/README.md"),
    "emitted_mark_phase": ("Emitted phase read on arriving marked material", OPENWAVE / "row_22/README.md"),
    "emitted_cubic_return": ("Reversed and cubed returns on the emitted-source mark", OPENWAVE / "row_22/emitted_return/README.md"),
    "same_pair_colour_work": ("Endpoint colour readings on the anchored separation-work circuit", OPENWAVE / "row_22/work_endpoints/README.md"),
    "collective_endpoint": ("Collective endpoint fusion and transported-reference returns", OPENWAVE / "row_22/collective_endpoint/README.md"),
    "collective_link": ("Collective endpoint at the center gateway", OPENWAVE / "row_22/collective_link/README.md"),
    "interacting_link": ("Occupied gateway pairing and cold receiver work", OPENWAVE / "row_22/interacting_link/README.md"),
    "archive_marked_phase": ("Circular phase on archived marked material", OPENWAVE / "row_22/archive_phase/README.md"),
    "independent_bulk_rod": ("Independent range control for an interior charge receiver", OPENWAVE / "row_20/independent_rod/README.md"),
    "horizon_radial_readout": ("Calibrating radial null drift on the level-202 screen", OPENWAVE / "gravity_geometry/row28_level/horizon_front_pilot/RADIAL_READOUT.md"),
    "boundary_arrival": ("Equal-range boundary-arrival and work records", OPENWAVE / "row_20/boundary_arrival/README.md"),
    "marked_colour_phase": ("The phase carried by the marked triplet", OPENWAVE / "row_22/marked_route_phase/README.md"),
    "shared_colour_route": ("Phase on two routes with one public record", OPENWAVE / "row_22/shared_route_record/README.md"),
    "encoded_colour_cycle": ("Cubic phase comparison on two triplets", OPENWAVE / "row_22/encoded_cycle/README.md"),
    "closed_colour_route": ("Closed-route records on the transported mark", OPENWAVE / "row_22/closed_route/README.md"),
    "source_orientation": ("Source orientation at a fixed receiver", OPENWAVE / "row_22/source_orientation/README.md"),
    "transported_phase": ("Phase after a recorded gateway arrival", OPENWAVE / "row_22/transported_phase/README.md"),
    "transported_fusion": ("Material fusion at the receiving port", OPENWAVE / "row_22/transported_fusion/README.md"),
    "ordinary_dispersion": ("Ordinary motion on formed donors", OPENWAVE / "row_02/ordinary_dispersion/README.md"),
    "lepton_tags_free": ("Mass-blind interaction tags on formed donors", OPENWAVE / "row_11/mass_blind/README.md"),
    "common_recoil": ("Common signed recoil on formed donors", OPENWAVE / "row_02/common_recoil/README.md"),
    "arriving_tags": ("Mass-blind phase readings on arriving charge", OPENWAVE / "row_11/arriving_tags/README.md"),
    "held_daughter_order": ("Daughter ordering on held sphere donors", OPENWAVE / "row_11/held_daughter_order/README.md"),
    "heralded_parent_order": ("Orthogonal parents and transported daughter frames", OPENWAVE / "row_11/heralded_parent_order/README.md"),
    "charged_phase_transfer": ("Path phase on arriving charged material", OPENWAVE / "row_02/charged_phase_transfer/README.md"),
    "matched_axis_order": ("Charged daughter ordering across calibrated readers", OPENWAVE / "row_11/matched_axis_order/README.md"),
    "charged_gateway_phase": ("Phase on charge arriving across a sphere gateway", OPENWAVE / "row_02/charged_gateway_phase/README.md"),
    "neutral_helicity_order": ("Daughter ordering under reversed neutral helicity", OPENWAVE / "row_11/neutral_helicity_order/README.md"),
    "gateway_clock_store": ("Internal energy transfer from arriving gateway charge", OPENWAVE / "row_02/gateway_clock_store/README.md"),
    "gateway_exit_fringe": ("Clock forecast of charge position at a coherent gateway exit", OPENWAVE / "row_02/gateway_exit_fringe/README.md"),
    "advance_meter_order": ("Intermediate material advance and daughter order", OPENWAVE / "row_11/advance_meter_order/README.md"),
    "advance_history_reconstruction": ("Separately reconstructed charge routes and daughter interference", OPENWAVE / "row_11/advance_history_reconstruction/README.md"),
    "gateway_exit_continuation": ("Spatial fringe and native continuation of the gateway exit", OPENWAVE / "row_02/gateway_exit_continuation/README.md"),
    "gateway_reciprocal_impulse": ("Joint material and support impulse on the gateway release", OPENWAVE / "row_02/gateway_reciprocal_impulse/README.md"),
    "gateway_native_parity": ("Signed translation and rung records after native exit bookings", OPENWAVE / "row_02/gateway_native_parity/README.md"),
    "gateway_dual_return": ("Both gateway payloads and the reassembled return readings", OPENWAVE / "row_02/gateway_dual_return/README.md"),
    "gateway_cyclic_clock": ("Repeated native countershift and finite phase-shell records", OPENWAVE / "row_02/gateway_cyclic_clock/README.md"),
    "gateway_cyclic_recoil": ("Reciprocal winding and independent clocks on the booked cyclic band", OPENWAVE / "row_02/gateway_cyclic_recoil/README.md"),
    "cyclic_optical_recoil": ("Optical winding and free phase on the cyclic countershift", OPENWAVE / "row_02/cyclic_optical_recoil/README.md"),
    "cyclic_recoil_refinement": ("Optical recoil on coarse and staggered native periods", OPENWAVE / "row_02/cyclic_recoil_refinement/README.md"),
    "extended_cyclic_recoil": ("Same optical recoil on a separate twenty-port native cycle", OPENWAVE / "row_02/extended_cyclic_recoil/README.md"),
    "cyclic_drive_work": ("Measured grating work on cyclic recoil", OPENWAVE / "row_02/cyclic_drive_work/README.md"),
    "released_energy_receiver": ("Cold receiver and switching work after optical release", OPENWAVE / "row_02/released_energy_receiver/README.md"),
    "ranged_release": ("Ranged recoil, free phase and work on the aligned release", OPENWAVE / "row_02/ranged_release/README.md"),
    "matched_native_flight": ("Opposite-winding clocks on matched native flight", OPENWAVE / "row_02/matched_native_flight/README.md"),
    "direction_mixing": ("Shared native appointments and opposite-flight comparisons", OPENWAVE / "row_02/direction_mixing/README.md"),
    "held_native_recoil": ("Held native recoil phase and winding", OPENWAVE / "row_02/held_native_recoil/README.md"),
    "rest_work_boundary": ("Common rest-work receiver and complete inventory", OPENWAVE / "row_02/rest_work_boundary/README.md"),
    "local_rest_work": ("Separated singleton work and dependence on the two loads", OPENWAVE / "row_02/local_rest_work/README.md"),
    "pair_removal_spectroscopy": ("Differential removal and same-material echo", OPENWAVE / "row_02/pair_removal_spectroscopy/README.md"),
    "native_recoil_records": ("Native orbital records from the optical phase challenge", OPENWAVE / "row_02/native_recoil_records/README.md"),
    "parallel_native_band": ("Common public tape for two native handoffs", OPENWAVE / "row_02/parallel_native_band/README.md"),
    "repeated_native_clock": ("Native orbital clock on two closed returns", OPENWAVE / "row_02/repeated_native_clock/README.md"),
    "terminal_impulse_daughter": ("Joint signed material transfer and charged daughter", OPENWAVE / "row_11/terminal_impulse_daughter/README.md"),
    "current_probe_tradeoff": ("Independent daughter discrimination and signed collection rates", OPENWAVE / "row_11/current_probe_tradeoff/README.md"),
    "coherent_probe_exit": ("Daughter-sensitive coherent material transfer at fixed signs", OPENWAVE / "row_11/coherent_probe_exit/README.md"),
    "feedforward_probe_exit": ("Raw daughter collection after physical sign feedback", OPENWAVE / "row_11/feedforward_probe_exit/README.md"),
    "native_service_memory": ("Three orbital tags after withheld and retained native service histories", OPENWAVE / "row_11/native_service_memory/README.md"),
    "native_face_census": ("All retained triangle schedules on the held singleton windows", OPENWAVE / "row_11/native_face_census/README.md"),
    "ratio_census": ("Shared-scale comparison of fixed charged-lepton line dictionaries", OPENWAVE / "row_11/ratio_census/README.md"),
    "decay_graph": ("Cold charged daughter graph and all six assignments", OPENWAVE / "row_11/decay_graph/README.md"),
    "two_collector_work": ("Two separately read neutral outputs and the signed work record", OPENWAVE / "row_11/two_collector_work/README.md"),
    "sparse_formation": ("Local formation replay and selected level-14 records", OPENWAVE / "row_11/sparse_formation/README.md"),
    "gateway_recoil": ("Reciprocal link phase and two energy readings on gateway charge", OPENWAVE / "row_02/gateway_recoil/README.md"),
    "same_arrival_recoil": ("Joint recoil reads on native level-202 arrivals", OPENWAVE / "row_11/large_slice/same_arrival_recoil/README.md"),
    "archive_lepton_enrollment": ("Charged-donor and two-receiver enrollment on 1,000 booked sweeps", OPENWAVE / "row_11/large_slice/lepton_search/README.md"),
    "archive_particle_search": ("Parallel particle comparisons on the 10-million-cell archive", OPENWAVE / "row_11/large_slice/PARTICLE_SEARCH.md"),
    "archived_species_tests": ("Species tests on identified 10M observer bookings", OPENWAVE / "row_11/large_slice/PARTICLE_FAMILY_ASSIGNMENTS.md"),
    "electron_direct_arrival": ("Direct transfer of the enrolled X orbital", OPENWAVE / "row_11/large_slice/lepton_search/DIRECT_X_ARRIVAL.md"),
    "electron_role_history": ("Charged daughter ordering across 1,000 bookings", OPENWAVE / "row_11/large_slice/lepton_search/ELECTRON_ROLE_HISTORY.md"),
    "electron_coulomb_charge": ("Finite Coulomb unit and exchange on X", OPENWAVE / "row_11/large_slice/lepton_search/electron_spin_charge.md"),
    "electron_spectator_recoil": ("Source and work on the two-mark recoil meter", OPENWAVE / "row_11/large_slice/lepton_search/spectator_x_recoil.md"),
    "photon_native_routes": ("Two-hop shared signs and held wave test", OPENWAVE / "row_11/large_slice/boson_search/photon_routes.md"),
    "photon_transverse_coincidence": ("Polarization transfer and coincidence controls", OPENWAVE / "row_11/large_slice/boson_search/transverse_coincidence.md"),
    "neutral_first_partner": ("First charged partners on two central neutral links", OPENWAVE / "row_11/large_slice/lean_lepton_evidence/NEUTRAL_CURRENT.md"),
    "optical_work_absorption": ("Source loss, absorber gain and local work on the optical gateway", OPENWAVE / "row_11/large_slice/boson_search/native_absorption/README.md"),
    "regional_charge_release": ("Signed charge and donor provenance across X’s first gateway", OPENWAVE / "row_11/large_slice/lepton_search/native_charge_release/README.md"),
    "weak_scalar_response": ("Signed weak receiver and held scalar impulse response", OPENWAVE / "row_11/large_slice/boson_search/vertex_or_transient/README.md"),
    "optical_two_hop_work": ("Two-hop optical receiver and independent work supply", OPENWAVE / "row_11/large_slice/boson_search/two_hop_work/README.md"),
    "signed_x_boundary_flux": ("Signed counting field and X provenance at the first boundary", OPENWAVE / "row_11/large_slice/lepton_search/boundary_flux/README.md"),
    "neutral_phase_current": ("Neutral phase and signed current on a marked partner", OPENWAVE / "row_11/large_slice/lean_lepton_evidence/NEUTRAL_PHASE_CURRENT.md"),
    "equal_clock_scalar": ("Donor-linked scalar response on a second gateway at equal clock readings", OPENWAVE / "row_11/large_slice/boson_search/equal_clock_scalar/README.md"),
    "active_material_work": ("Live material and recorded booking on the active optical bridge", OPENWAVE / "row_11/large_slice/boson_search/active_material_work/README.md"),
    "neutral_partner_selectivity": ("Independent charged partner tags and neutral selection rates", OPENWAVE / "row_11/large_slice/lean_lepton_evidence/NEUTRAL_PARTNER_SELECTIVITY.md"),
    "scalar_material_probe": ("Calibrated material response and scalar on both marked gateways", OPENWAVE / "row_11/large_slice/boson_search/scalar_material_probe/README.md"),
    "dressed_flux": ("Dressed gauge flux and X’s observer records", OPENWAVE / "row_11/large_slice/lepton_search/dressed_flux/README.md"),
    "history_triality": ("Conserved colour-centre read from two successive signed seam banks", OPENWAVE / "row_22/lean_10m_evidence/HISTORY_TRIALITY.md"),
    "posted_polarization": ("Polarization witness across an ordinary booked cut", OPENWAVE / "row_11/large_slice/boson_search/posted_polarization/README.md"),
    "fresh_charge_conservation": ("Conservation of additive current under fresh bookings", OPENWAVE / "row_11/large_slice/lepton_search/fresh_charge_conservation/README.md"),
    "collective_scalar_clock": ("Independent collective clock on the trace scalar", OPENWAVE / "row_11/large_slice/boson_search/collective_scalar_clock/README.md"),
    "gateway_gauss": ("Gauss balance on the responding optical gateways", OPENWAVE / "row_11/large_slice/boson_search/gateway_gauss/README.md"),
    "shared_gauge_link": ("Signed crossing, persistent link and Gauss on the X seam", OPENWAVE / "row_11/large_slice/lepton_search/shared_gauge_link/README.md"),
    "neutral_partner_return": ("A common return distinguishes neutral and marked orbital tags", OPENWAVE / "row_11/large_slice/lean_lepton_evidence/NEUTRAL_PARTNER_RETURN.md"),
    "scalar_neutral_mixing": ("Neutral electroweak comparison on the two calibrated scalar gateways", OPENWAVE / "row_11/large_slice/boson_search/scalar_neutral_mixing/README.md"),
    "closed_return": ("Closed optical path with independently archived return contacts", OPENWAVE / "row_11/large_slice/boson_search/closed_return/README.md"),
    "persistent_x_loop": ("X return with three persistent signed electric-link records", OPENWAVE / "row_11/large_slice/lepton_search/persistent_x_loop/README.md"),
    "neutral_axis_leakage": ("Held closure of the two circular neutral tags", OPENWAVE / "row_11/large_slice/lean_lepton_evidence/NEUTRAL_AXIS_LEAKAGE.md"),
    "weak_order_doublet": ("Perpendicular half-turn order and the weak doublet", OPENWAVE / "row_11/large_slice/boson_search/weak_order_doublet/README.md"),
    "x_loop_work": ("Separate field and material work ledgers on the X loop", OPENWAVE / "row_11/large_slice/lepton_search/x_loop_work/README.md"),
    "neutral_transport_frame": ("Held fixed-plane bound and a transported neutral reference", OPENWAVE / "row_11/large_slice/lean_lepton_evidence/NEUTRAL_TRANSPORT_FRAME.md"),
    "local_weak_code": ("Local weak order, independent leakage and signed-charge checks", OPENWAVE / "row_11/large_slice/boson_search/local_weak_code/README.md"),
    "field_phase_ambiguity": ("Transverse optical field and the ordinary tape under a phase-only coupling", OPENWAVE / "row_11/large_slice/boson_search/field_phase_ambiguity/README.md"),
    "neutral_phase_frame": ("Independent transverse phase reference on the held neutral return", OPENWAVE / "row_11/large_slice/lean_lepton_evidence/NEUTRAL_PHASE_FRAME.md"),
    "sourced_field_capture": ("Sourced field and separately metered optical capture", OPENWAVE / "row_11/large_slice/boson_search/sourced_field_capture/README.md"),
    "x_hop_reciprocity": ("Sequential work balance on the X loop", OPENWAVE / "row_11/large_slice/lepton_search/x_hop_reciprocity/README.md"),
    "charged_address_doublet": ("Closure, weak order and signed charge on one address code", OPENWAVE / "row_11/large_slice/boson_search/charged_address_doublet/README.md"),
    "coherent_optical_work": ("Phase and conserved work on the same optical return", OPENWAVE / "row_11/large_slice/boson_search/coherent_optical_work/README.md"),
    "x_gauss_work": ("Coulomb work and an independently prepared transverse field", OPENWAVE / "row_11/large_slice/lepton_search/x_gauss_work/README.md"),
    "third_booking_triality": ("Held three-bank colour-centre comparison", OPENWAVE / "row_22/lean_10m_evidence/THIRD_BOOKING_TRIALITY.md"),
    "posted_charge_memory": ("Charge and dark order before recording the posted history", OPENWAVE / "row_11/large_slice/boson_search/posted_charge_memory/README.md"),
    "cross_owner_field": ("Inter-owner field support and independently metered uptake", OPENWAVE / "row_11/large_slice/boson_search/cross_owner_field/README.md"),
    "x_work_readout": ("Independent electric circulation forecast of X work", OPENWAVE / "row_11/large_slice/lepton_search/x_work_readout/README.md"),
    "winding_colour_reference": ("Colour quadratures from a supplied electric winding", OPENWAVE / "row_22/winding_colour_reference/README.md"),
    "neutral_partner_fidelity": ("Partner selectivity and Bell fidelity on one marked transfer", OPENWAVE / "row_11/large_slice/lean_lepton_evidence/NEUTRAL_PARTNER_FIDELITY.md"),
    "neutral_sign_eraser": ("Partner selectivity and phase with coherent sign labels", OPENWAVE / "row_11/large_slice/lean_lepton_evidence/NEUTRAL_SIGN_ERASER.md"),
    "gateway_pair_field": ("Pairwise field support across the booked gateways", OPENWAVE / "row_11/large_slice/boson_search/gateway_pair_field/README.md"),
    "weak_scalar_record": ("Same scalar counts and different weak charge echoes", OPENWAVE / "row_11/large_slice/boson_search/weak_scalar_record/README.md"),
    "x_passive_calorimetry": ("Recoverable work on returned and parked X", OPENWAVE / "row_11/large_slice/lepton_search/x_passive_calorimetry/README.md"),
    "weak_scalar_overlap": ("Independent overlap forecasts for the scalar charge echo", OPENWAVE / "row_11/large_slice/boson_search/weak_scalar_overlap/README.md"),
    "matched_winding_colour": ("Material colour quadratures at fixed electric winding", OPENWAVE / "row_22/matched_winding_colour/README.md"),
    "paired_field_coherent_arrival": ("Joint field work, energy and phase on the paired return", OPENWAVE / "row_11/large_slice/boson_search/paired_field_coherent_arrival/README.md"),
    "x_dressed_translation": ("Dressed one-step motion and the complete-turn phase ambiguity", OPENWAVE / "row_11/large_slice/lepton_search/x_dressed_translation/README.md"),
    "antisymmetric_transport": ("Antisymmetric acceptance and the two-port colour phase", OPENWAVE / "row_22/antisymmetric_transport/README.md"),
    "posted_response_rank": ("One-booking optical response to two independent launch directions", OPENWAVE / "row_11/large_slice/boson_search/posted_response_rank/README.md"),
    "x_kinetic_range": ("Independent kinetic calibration of the dressed X guide", OPENWAVE / "row_11/large_slice/lepton_search/x_kinetic_range/README.md"),
    "neutral_sign_record_budget": ("Charge and phase with partial sign records", OPENWAVE / "row_11/large_slice/lean_lepton_evidence/NEUTRAL_SIGN_RECORD_BUDGET.md"),
    "neutral_count_record": ("Charge and phase with a public tally and returned padding", OPENWAVE / "row_11/large_slice/lean_lepton_evidence/NEUTRAL_COUNT_RECORD.md"),
    "two_posted_responses": ("Two optical source directions through successive posted records", OPENWAVE / "row_11/large_slice/boson_search/two_posted_responses/README.md"),
    "x_short_exposure_work": ("Signed distance-two X arrivals at independent short exposures", OPENWAVE / "row_11/large_slice/lepton_search/x_short_exposure_work/README.md"),
    "scalar_neutral_echo": ("Complete neutral response of the scalar charge echo", OPENWAVE / "row_11/large_slice/boson_search/scalar_neutral_echo/README.md"),
    "optical_posting_frontier": ("Optical responses across the complete donor boundary", OPENWAVE / "row_11/large_slice/boson_search/optical_posting_frontier/README.md"),
    "x_probe_work": ("Supplied probe work and native booked work on X", OPENWAVE / "row_11/large_slice/lepton_search/x_probe_work/README.md"),
    "native_sign_word": ("Neutral phase with separate counts and complete sign words", OPENWAVE / "row_11/large_slice/lean_lepton_evidence/native_sign_word/README.md"),
    "neutral_mark_reference": ("Signed weak and common mark phases on a triplet reference", OPENWAVE / "row_11/large_slice/boson_search/neutral_mark_reference/README.md"),
    "retained_optical_arrival": ("Coherent optical transfer and clock energy for each retained sign word", OPENWAVE / "row_11/large_slice/boson_search/retained_optical_arrival/README.md"),
    "x_radar_impulse": ("Independent side range and impulse ambiguities on the charged X", OPENWAVE / "row_11/large_slice/lepton_search/x_radar_impulse/README.md"),
    "retained_host_rejection": ("Source orbital contrast on a signed charge exchange", OPENWAVE / "row_11/large_slice/lean_lepton_evidence/retained_host_rejection/README.md"),
    "scalar_retained_current": ("Retained scalar signs with a charge and link check", OPENWAVE / "row_11/large_slice/boson_search/scalar_retained_current/README.md"),
    "shared_gap_polarization": ("Two optical responses at one clock gap", OPENWAVE / "row_11/large_slice/boson_search/shared_gap_polarization/README.md"),
    "x_extended_rod": ("Extended keyed ranges and clock reads on the X owner", OPENWAVE / "row_11/large_slice/lepton_search/x_extended_rod/README.md"),
    "phase_tag_dipole": ("Finite charge dipole on the phase-tagged arrival", OPENWAVE / "row_11/large_slice/lean_lepton_evidence/phase_tag_dipole/README.md"),
    "scalar_ordered_ladder": ("Commanded signed steps from the two scalar orders", OPENWAVE / "row_11/large_slice/boson_search/scalar_ordered_ladder/README.md"),
    "retained_momentum_aperture": ("Signed spatial phase across a retained optical arrival", OPENWAVE / "row_11/large_slice/boson_search/retained_momentum_aperture/README.md"),
    "x_orbital_rulers": ("Independent orbital displacement rulers on the charged X owner", OPENWAVE / "row_11/large_slice/lepton_search/x_orbital_rulers/README.md"),
    "partner_clock_tags": ("Marked partner clock and neutral selection at fixed charge", OPENWAVE / "row_11/large_slice/lean_lepton_evidence/partner_clock_tags/README.md"),
    "scalar_return_circulation": ("Link circulation and records on the directional scalar return", OPENWAVE / "row_11/large_slice/boson_search/scalar_return_circulation/README.md"),
    "successive_optical_apertures": ("Optical phase across an upstream arm and a cold receiver", OPENWAVE / "row_11/large_slice/boson_search/successive_optical_apertures/README.md"),
    "x_return_ruler": ("Tagged material range and link work on the X return", OPENWAVE / "row_11/large_slice/lepton_search/x_return_ruler/README.md"),
    "partner_repeat_decoder": ("Three orbital tags from a repeated matched-charge comparison", OPENWAVE / "row_11/large_slice/lean_lepton_evidence/partner_repeat_decoder/README.md"),
    "scalar_booked_return": ("Compensated scalar return on the archived booking order", OPENWAVE / "row_11/large_slice/boson_search/scalar_booked_return/README.md"),
    "cold_optical_rebooking": ("Upstream phase at the cold receiver after a retained rebooking", OPENWAVE / "row_11/large_slice/boson_search/cold_optical_rebooking/README.md"),
    "x_gauss_endpoint_ruler": ("X endpoint ruler and complete field refund", OPENWAVE / "row_11/large_slice/lepton_search/x_gauss_endpoint_ruler/README.md"),
    "charged_partner_retrodiction": ("Predict the original marked partner's terminal clock label", OPENWAVE / "row_11/large_slice/lean_lepton_evidence/charged_partner_retrodiction/README.md"),
    "scalar_full_cell_return": ("Full-cell scalar return and a false match on one link", OPENWAVE / "row_11/large_slice/boson_search/scalar_full_cell_return/README.md"),
    "ranged_optical_steps": ("Cold optical phase across two ranged gateways", OPENWAVE / "row_11/large_slice/boson_search/ranged_optical_steps/README.md"),
    "x_refund_fringe": ("Work records and orbital phase on the refunded X arrival", OPENWAVE / "row_11/large_slice/lepton_search/x_refund_fringe/README.md"),
    "marked_tag_transport": ("Marked clock labels through the next booked service", OPENWAVE / "row_11/large_slice/lean_lepton_evidence/marked_tag_transport/README.md"),
    "scalar_timed_field_return": ("Timed field work after the matched scalar link return", OPENWAVE / "row_11/large_slice/boson_search/scalar_timed_field_return/README.md"),
    "cold_optical_carrier_phase": ("Vacuum phase and polarization on the arrived cold line", OPENWAVE / "row_11/large_slice/boson_search/cold_optical_carrier_phase/README.md"),
    "x_pooled_work": ("Phase-pooled X work against an independent store", OPENWAVE / "row_11/large_slice/lepton_search/x_pooled_work/README.md"),
    "collective_partner_tag": ("Joint three-sector tag on a shared marked turn", OPENWAVE / "row_11/large_slice/lean_lepton_evidence/collective_partner_tag/README.md"),
    "scalar_booked_field_control": ("Timed scalar return with booked local face pulses", OPENWAVE / "row_11/large_slice/boson_search/scalar_booked_field_control/README.md"),
    "x_whole_spatial_turn": ("Whole spatial turn on the dressed X arrival", OPENWAVE / "row_11/large_slice/lepton_search/x_whole_spatial_turn/README.md"),
    "collective_transverse_receiver": ("Two collective transverse directions on one receiver clock", OPENWAVE / "row_11/large_slice/boson_search/collective_transverse_receiver/README.md"),
    "cold_current_attachment": ("Gauge attachment of the cold optical transition", OPENWAVE / "row_11/large_slice/boson_search/cold_current_attachment/README.md"),
    "native_record_reach": ("Native ordinary source response in complete local records", OPENWAVE / "row_11/large_slice/boson_search/native_record_reach/README.md"),
    "archive_particle_premises": ("Lean particle and force premises on the 10-million-cell archive", OPENWAVE / "row_11/large_slice/LEAN_PARTICLE_PREMISES.md"),
    "archive_mass_calibration": ("Held mass and clock calibrations on archived sphere settings", OPENWAVE / "row_11/large_slice/MASS_CALIBRATION.md"),
    "archive_boson_search": ("W, Z, scalar, photon and colour comparisons on nine archive settings", OPENWAVE / "row_11/large_slice/boson_search/README.md"),
    "gateway_optical": ("Optical recoil and free material clocks on two archived gateway releases", OPENWAVE / "row_02/gateway_optical/README.md"),
    "linear_recoil": ("Signed recoil on an open rail", OPENWAVE / "row_02/linear_recoil/README.md"),
    "conditioned_transport": ("Conserved work on the conditioned cell", OPENWAVE / "gravity_geometry/row26_stationarity/conditioned_stress/TRANSPORT.md"),
    "single_source_axes": ("One charge and three radar directions", OPENWAVE / "row_20/single_source_axes/README.md"),
    "endpoint_colour": ("Colour on the actual endpoints", OPENWAVE / "row_22/endpoint_colour/README.md"),
    "charged_flight": ("Motion of freely formed charged donors", OPENWAVE / "row_02/charged_flight/README.md"),
    "conditioned_stress": ("Signed ordinary action on the conditioned cell", OPENWAVE / "gravity_geometry/row26_stationarity/conditioned_stress/README.md"),
    "theorem_review": ("Cross-row theorem review", HERE / "THEOREM_REVIEW.md"),
    "mobile_screening": ("OW-22 mobile screening", OPENWAVE / "row_22/mobile_screening/README.md"),
    "polarized_ceiling": ("Twelve-tag stationary cell", OPENWAVE / "gravity_geometry/row26_stationarity/conditioned_equilibrium/README.md"),
    "switch_work": ("OW-02 switching work", OPENWAVE / "row_02/conversion_calibration/SWITCH_WORK.md"),
    "held_transfer": ("OW-26 held strain comparison", OPENWAVE / "gravity_geometry/row26_stationarity/proper_ball/HELD_TRANSFER.md"),
    "ow08_status": ("OW-08 scientific filing assessment", OPENWAVE / "submission_readiness/REVIEW.md"),
    "ow08_fixed_receiver": ("OW-08 fixed receiver and energy provenance", OPENWAVE / "row_08/fixed_receiver/README.md"),
    "ow08_orbital_exchange": ("Which orbital receivers can absorb the one-end placement gap?", OPENWAVE / "row_08/orbital_exchange/README.md"),
    "repair_fixed_points": ("Tracial repair calibration and fixed points", OPENWAVE / "row_04/number_closure/README.md"),
    "ow09_status": ("OW-09 local decision", REVIEW_PACKETS / "row_09_submission/STATUS.json"),
    "ow08_full_packet": ("Frozen OW-08 source/time/wire packet", REVIEW_PACKETS / "row_08_submission/README.md"),
    "ow09_full_packet": ("OW-09 full local submission packet", REVIEW_PACKETS / "row_09_submission/README.md"),
    "law": ("Law and clock specification", LAW / "SPEC.md"),
    "shapes": ("Protected shape records", DEFECTS / "catalogue.json"),
    "patterns": ("Sphere detector counts", FORMATION / "patterns.json"),
    "formation": ("Sphere preparation and detectors", FORMATION / "README.md"),
    "activation": ("Interior counts by gateway activity", FORMATION / "activation.json"),
    "intervention": ("Paired boundary replays", FORMATION / "boundary_control.json"),
    "map": ("Sphere measurement map", FORMATION / "RECORD_MAP.png"),
    "activity": ("First-sweep repair census", FAMILY / "sphere_effort/bookings.json"),
    "effort": ("Matched repair histories and counts", FAMILY / "sphere_effort/results.json"),
    "angular_cost": ("Seam contrast and angular-frequency banks", FAMILY / "sphere_effort/seam_spectrum.json"),
    "effort_plot": ("Measured activity and coincidences", FAMILY / "sphere_effort/coincidences.png"),
    "symmetry": ("Gauge response on the Mamenas–Visser cell", FAMILY / "gauge_symmetry/README.md"),
    "symmetry_data": ("Carrier and polarization readings", FAMILY / "gauge_symmetry/results.json"),
    "gauge_lines": ("Five-seam spectra for both current settings", FAMILY / "gauge_symmetry/lines.json"),
    "tangent": ("Independent weak-current response counts", FAMILY / "gauge_symmetry/tangent.json"),
    "phase_reference": ("Coherent central-phase counts", FAMILY / "gauge_symmetry/reference.json"),
    "mass_catalogue": ("Particle mass comparisons", FAMILY / "mass_catalogue.json"),
    "kinetic": ("Repair and measured inertia", FAMILY / "repair_inertia/README.md"),
    "kinetic_plot": ("Repair phase and measured packet response", FAMILY / "repair_inertia/response.png"),
    "kinetic_positions": ("Complete packet position histograms, gzip", FAMILY / "repair_inertia/positions.json.gz"),
    "kinetic_data": ("Position-based inertia measurements", FAMILY / "repair_inertia/results.json"),
    "family_band": ("Finite rank-three icosahedral band", RER / "Lean/Screen/A5FamilyBand.lean"),
    "branch_phase": ("Branch phase invariance", LAW / "openwave/row_02/BranchPhase.lean"),
    "gauge_theorem": ("OPH gauge-structure paper", RER / "paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex"),
    "particle_theorem": ("OPH particle representation paper", RER / "paper/deriving_the_particle_zoo_from_observer_consistency.tex"),
    "family_overview": ("Family measurements and mass calibration", FAMILY / "README.md"),
    "survey": ("Blind observer catalogue", OBSERVER / "README.md"),
    "observer": ("Blind survey records", OBSERVER / "records.json"),
    "joint": ("Finite joint-phase witness", OBSERVER / "JointWitness.lean"),
    "modes": ("Independent polarization histories", PARTICLE / "observer_histories.json"),
    "polarization": ("Finite polarization identities", PARTICLE / "ObserverPolarization.lean"),
    "particles": ("Particle detector counts", PARTICLE / "records.json"),
    "assignments": ("Particle comparisons", PARTICLE / "FIELD_CANDIDATES.md"),
    "colour": ("Colour and face witness identities", PARTICLE / "ColourReadout.lean"),
    "spacing": ("Finite seam spacing bound", PARTICLE / "SeamSpectrum.lean"),
    "energy": ("Rest-energy comparison", LAW / "openwave/row_02/README.md"),
    "pairs": ("Stable-pair readout", LAW / "openwave/row_04/README.md"),
    "electron_openwave": ("Electron experiments across the seven OpenWave rows", OPENWAVE / "ELECTRON_ROWS.md"),
    "electron_release_review": ("Independent review of the seven OpenWave criteria", OPENWAVE / "electron_review/README.md"),
    "electron_packets": ("Seven electron review packets and open premises", OPENWAVE / "electron_submission/README.md"),
    "electron_packet_review": ("Independent decisions on the seven electron packets", OPENWAVE / "electron_submission/REVIEW.md"),
    "electron_transport": ("Recoil, free clocks, stability and charged exchange", OPENWAVE / "electron_transport/README.md"),
    "electron_transport_review": ("Independent reviews of the seven current electron rows", OPENWAVE / "electron_transport/REVIEW.md"),
    "neutral_booking_census": ("Neutral release over the eight-sign booking menu", OPENWAVE / "row_09/booking_census/README.md"),
    "electron_transport_bundle_download": ("Download all current row packets and sources (.zip)", OPENWAVE / "electron_transport/BUNDLE.zip"),
    "electron_transport_science_download": ("Download the six current experiments (.zip)", OPENWAVE / "electron_transport/SCIENCE.zip"),
    "electron_observations": ("Source-matched electron measurements", OPENWAVE / "electron_observations/README.md"),
    "electron_shell_charge": ("Why the tag-1 angular shell reads zero on the charge meter", OPENWAVE / "electron_observations/reviews/charge_field.md"),
    "electron_observations_review": ("Independent source and filing reviews", OPENWAVE / "electron_observations/REVIEW.md"),
    "electron_observations_bundle_download": ("Download preceding seven packets and source (.zip)", OPENWAVE / "electron_observations/BUNDLE.zip"),
    "electron_observations_science_download": ("Download preceding acquisition kit (.zip)", OPENWAVE / "electron_observations/SCIENCE.zip"),
    "electron_closure": ("Earlier electron closure measurements", OPENWAVE / "electron_closure/README.md"),
    "electron_closure_review": ("Independent challenges to the electron measurements", OPENWAVE / "electron_closure/REVIEW.md"),
    "electron_closure_bundle_download": ("Download preceding closure edition (.zip)", OPENWAVE / "electron_closure/BUNDLE.zip"),
    "electron_closure_science_download": ("Download the new electron acquisitions (.zip)", OPENWAVE / "electron_closure/SCIENCE.zip"),
    "electron_followup": ("New electron measurements and seven follow-up packets", OPENWAVE / "electron_followup/README.md"),
    "electron_followup_review": ("Independent decisions on the follow-up packets", OPENWAVE / "electron_followup/REVIEW.md"),
    "electron_followup_science_download": ("Download the follow-up scientific source (.zip)", OPENWAVE / "electron_followup/SCIENCE.zip"),
    "field": ("Clocked field release", EXPERIMENTS / "mamenas_visser/CLOCK_FIELD.md"),
    "flight": ("Field receiver counts", EXPERIMENTS / "mamenas_visser/defect_field.json"),
    "times": ("Two clock-hand readings", EXPERIMENTS / "mamenas_visser/clock_comparison.json"),
    "maxwell": ("Finite Maxwell limit", RER / "Lean/Screen/SeamMaxwellContinuum.lean"),
    "charged": ("Charged-current theorem", RER / "Lean/Screen/ChargedCurrentDictionary.lean"),
    "neutral": ("Neutral-current theorem", RER / "Lean/Screen/NeutralCurrentDictionary.lean"),
    "scalar": ("Electroweak scalar theorem", RER / "Lean/Screen/ElectroweakBreakingComposition.lean"),
    "matter": ("Matter representation table", RER / "code/defect_particle_classes/PROOF.md"),
    "einstein": ("Einstein implication and premises", RER / "paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex"),
}
for family, folder in FAMILY_FOLDERS.items():
    SOURCES[folder] = (family + " experiment", FAMILY / folder / "README.md")
    SOURCES[folder + "_mass"] = (family + " mass experiment", FAMILY / folder / "mass/README.md")
    SOURCES[folder + "_mass_data"] = (family + " mass records", FAMILY / folder / "mass/results.json")
    receipt = "records.json" if folder == "nucleons" else "results.json"
    SOURCES[folder + "_data"] = (family + " detector records", FAMILY / folder / receipt)
ASSIGNMENT_GROUPS = {"leptons": "Lepton assignments", "bosons": "Boson assignments",
                     "colour_matter": "Quark and nucleon assignments"}
for folder, title in ASSIGNMENT_GROUPS.items():
    base = FAMILY / "assignments" / folder
    SOURCES["test_" + folder] = (title, base / "README.md")
    SOURCES["data_" + folder] = (title + " · detector counts", base / "results.json")
SOURCES.update({
    "rest_mass": ("Measuring rest mass by recoil and standing phase", FAMILY / "rest_mass/README.md"),
    "rest_mass_data": ("Rest-mass detector counts and clock records", FAMILY / "rest_mass/results.json"),
    "rest_theorem": ("Finite recoil and relativistic mass-shell identities", FAMILY / "rest_mass/RestReadout.lean"),
    "gravity_chain": ("Observer measurements and the finite Einstein premises", LAW / "GRAVITY.md"),
    "gravity_mass": ("Active mass from volume and clock readings", FAMILY / "assignments/gravity_mass/README.md"),
    "gravity_mass_data": ("Volume and clock mass reconstruction", FAMILY / "assignments/gravity_mass/results.json"),
    "gravity_same": ("Two clock probes on the four weighed excitations", FAMILY / "assignments/gravity_mass/same_source.json"),
    "wired_angular": ("Angular records from twelve wired ports", FAMILY / "assignments/angular/README.md"),
    "wired_angular_data": ("Angular analyzer counts", FAMILY / "assignments/angular/results.json"),
    "angular_multiplets": ("Exact angular branching under icosahedral rotations", RER / "Lean/Screen/A5AngularMultiplets.lean"),
})
for group, name in ASSIGNMENT_GROUPS.items():
    folder = FAMILY / "particle_properties" / group
    SOURCES["props_" + group] = (name.replace("assignments", "property measurements"), folder / "README.md")
    SOURCES["props_" + group + "_data"] = (name + " · property counts", folder / "results.json")
for key, title in {"standard": "Independent Z clock and energy calibration", "identity": "Mass-blind electron tag",
                   "encoding": "Matched lepton charge and exchange tests", "cyclic_service": "Muon-anchored daughter and recoil experiment"}.items():
    folder = FAMILY / "electron_prediction" / key
    SOURCES["reverse_" + key] = (title, folder / "README.md")
    SOURCES["reverse_" + key + "_data"] = (title + " · detector counts", folder / "results.json")
SOURCES["reverse_report"] = ("Reverse electron calibration", FAMILY / "electron_prediction/README.md")
SOURCES["terminal_neutral_standard"] = (
    "Charged daughter against the neutral clock", OPENWAVE / "row_02/neutral_standard/README.md"
)
SOURCES["terminal_neutral_data"] = (
    "Signed-motion and clock comparisons", OPENWAVE / "row_02/neutral_standard/results.json"
)
SOURCES["free_recoil_phase"] = ("Opposite-winding interference", OPENWAVE / "row_02/recoil_interference/README.md")
SOURCES["conversion_calibration"] = ("Matched phase and reference-energy comparison", OPENWAVE / "row_02/conversion_calibration/README.md")
SOURCES["rest_phase_comparison"] = ("Occupied and clear phase comparison", OPENWAVE / "row_02/rest_reference/README.md")
SOURCES["singleton_work"] = ("Two-store removal experiment", OPENWAVE / "row_02/singleton_removal/README.md")
SOURCES["properties_index"] = ("Measured particle properties across families", FAMILY / "particle_properties/README.md")
SOURCES["hypotheses_index"] = ("Family tests and conclusions", FAMILY / "family_hypotheses/README.md")
SOURCES["discriminators_index"] = ("Particle identity and reference tests", FAMILY / "family_discriminators/README.md")
STATIC = {"": ("index.html", "text/html"), "atlas.css": ("atlas.css", "text/css"),
          "atlas.js": ("atlas.js", "text/javascript"), "guide.js": ("guide.js", "text/javascript"),
          "atlas-theme.css": ("atlas-theme.css", "text/css"),
          "planning.css": ("planning.css", "text/css"),
          "planning.js": ("planning.js", "text/javascript")}


def read(name):
    return json.loads(SOURCES[name][1].read_text(encoding="utf-8"))


def measurements(records):
    release = records["colour_and_nucleon_readings"]
    pairs = release["two_triplet_modes"]
    modes = []
    for lot, setting in pairs["source_key"].items():
        mode = setting["source"]
        if setting["setting"] == "native" and mode in records["gluon_directions"]:
            labs = pairs["archives"][lot]
            modes.append({
                "id": mode, "name": records["gluon_directions"][mode], "lot": lot,
                "word": labs[0]["sector_word"],
                "labs": [a["reader"]["matched_modes"] for a in labs],
                "lower": [a["reader"]["fidelity_intervals"][mode][0] for a in labs],
            })
    faces = {}
    for lot, setting in release["three_triplet_faces"]["source_key"].items():
        if setting["internal_source_or_control"] == "determinant":
            labs = release["three_triplet_faces"]["archives"][lot]
            faces[setting["sector_source"]] = {
                "lot": lot, "readings": [a["reader"]["signed_material_reading"] for a in labs],
                "conjugate": [a["reading_with_two_mark_reference"] for a in labs],
                "lower": [a["reader"]["determinant_fidelity_lower"] for a in labs],
            }
    return {
        "modes": sorted(modes, key=lambda r: r["id"]), "faces": faces,
        "confidence": release["joint_confidence_at_least"],
        "circular": records["circular_transfer"], "flight": records["field_comparison"],
        "transitions": [lab["accepted_tick_records"][0] for lab in records["clocked_internal_doublet"]],
        "scalar": records["scalar_and_feedback"]["equal_scalar_sources"],
    }


def particle_assignments(targets):
    assignments = {}
    known = {p.resolve(): key for key, (_, p) in SOURCES.items()}
    for group in ASSIGNMENT_GROUPS:
        rows = json.loads((FAMILY / "assignments" / group / "atlas.json").read_bytes())
        for target, row in rows.items():
            if target in assignments or not all(isinstance(row[k], str) and row[k].strip()
                    for k in ("observable", "premise", "consequence", "scope", "remaining")):
                raise ValueError(f"Invalid particle assignment for {target}")
            sources = ["test_" + group, "data_" + group]
            for relative in row["theorems"]:
                path = (RER / relative).resolve()
                if not path.is_relative_to(RER) or path.suffix not in {".lean", ".tex", ".py"} or not path.is_file():
                    raise ValueError(f"Invalid theorem source {relative}")
                if path not in known:
                    key = "theorem_" + hashlib.sha256(relative.encode()).hexdigest()[:16]
                    SOURCES[key] = (path.name, path)
                    known[path] = key
                sources.append(known[path])
            assignments[target] = {**row, "sources": sources}
    if set(assignments) != targets:
        raise ValueError("Assignment studies and particle catalogue cover different targets")
    return assignments


def particle_map(targets):
    """Resolve the mapping claims and their source-specific evidence."""
    groups = json.loads((HERE / "particle_map.json").read_bytes())
    covered = set()
    for group in groups:
        members = group["targets"]
        fields = ("name", "candidate", "measurement", "premise")
        if (not members or len(set(members)) != len(members)
                or covered.intersection(members)
                or not all(isinstance(group.get(k), str) and group[k].strip() for k in fields)):
            raise ValueError(f"Invalid particle map entry: {group}")
        covered.update(members)
        source_keys = []
        for relative in group["sources"]:
            path = (OPENWAVE / relative).resolve()
            if not (path.is_relative_to(OPENWAVE) or path.is_relative_to(FAMILY)) or not path.is_file():
                raise ValueError(f"Missing mapping evidence: {relative}")
            key = "mapping_" + hashlib.sha256(relative.encode()).hexdigest()[:16]
            title = path.read_text(encoding="utf-8").splitlines()[0].removeprefix("# ")
            SOURCES[key] = (title, path)
            source_keys.append(key)
        if not source_keys:
            raise ValueError(f"No comparison sources for {group['name']}")
        group["sources"] = source_keys
    if covered != targets:
        raise ValueError("Particle map and catalogue cover different targets")
    return groups


def particle_properties(targets):
    findings = {}
    fields = ("charge", "spin", "colour", "mass")
    for folder in ASSIGNMENT_GROUPS:
        path = FAMILY / "particle_properties" / folder / "atlas.json"
        rows = json.loads(path.read_bytes())
        for key, row in rows.items():
            if key in findings or not all(isinstance(row.get(k), str) and row[k].strip() for k in (*fields, "remaining")):
                raise ValueError(f"Incomplete property measurements for {key}")
            for component in row.get("components", []):
                if not all(isinstance(component.get(k), str) and component[k].strip() for k in ("label", *fields)):
                    raise ValueError(f"Incomplete component readout for {key}")
            if key in {"W", "gluon"} and len(row.get("components", [])) != {"W":2,"gluon":8}[key]:
                raise ValueError(f"Missing signed or colour component for {key}")
            findings[key] = {**row, "sources": ["props_"+folder, "props_"+folder+"_data"]}
    if set(findings) != targets:
        raise ValueError("Property measurements and target catalogue disagree")
    return findings


def recurrence_by_exposure(data):
    cuts = {str(n): {level: Counter() for level in data["levels"]} for n in data["exposures"]}
    threshold = (.99 + data["simultaneous_radius"]) * data["shots_per_match_detector"]
    for cell_record in data["records"]:
        for port in cell_record["ports"]:
            group = "active" if port["fired"] else "idle"
            for cut, exposure in enumerate(data["exposures"]):
                row = cuts[str(exposure)][cell_record["level"]]
                row[group] += 1
                if all(min(lab[cut]) > threshold for lab in port["correct_by_lab_cut_basis"]):
                    row[group + "_return"] += 1
    for level in data["levels"]:
        row = cuts["12"][level]
        if row["active_return"] + row["idle_return"] != data["counts"][str(level)]["all"]["resolved_return"]:
            raise ValueError("Atlas and recorded two-basis recurrence counts disagree")
    return cuts


def shared_frame_readouts(data):
    rows = []
    for lab in data["labs"]:
        by_tag = {tag: lot for lot, tag in lab["source_key"].items()}
        if set(by_tag) != {f"g{i}" for i in range(1, 9)}:
            raise ValueError("Shared-frame trial key is incomplete")
        rows.append({
            "orbits": {arm: {tag: panel["held"][lot]["compatible_by_depth"] for tag, lot in by_tag.items()}
                       for arm, panel in lab["orbit"].items()},
            "beacons": {arm: {tag: panel[lot]["compatible"] for tag, lot in by_tag.items()}
                        for arm, panel in lab["beacon_held"].items()},
        })
    return rows


def particle_hypotheses(particles):
    titles = {
        "charged_leptons": ("Work and passive decay", "charged_spectrum", "Address measurements and charged spectral lines"),
        "neutrinos": ("Local revival and distant detection", "neutral_relay", "Neutral relay with public comparison records"),
        "quarks": ("Colour conjugation and service order", "quark_triality", "Colour centre and quark triality"),
        "gauge_bosons": ("Face loops and local ordering", "live_feedback", "Local feedback and coherent transmission"),
        "scalar_boson": ("Scalar echoes and constituent rotations", "scalar_response", "Scalar perturbation and vector response"),
        "nucleons": ("Monitoring and possible binding", "nucleon_doublet", "Charge exchange and the nucleon doublet"),
    }
    first = FAMILY / "family_hypotheses"
    second = FAMILY / "family_discriminators"
    specs = []
    for family, folder in FAMILY_FOLDERS.items():
        targets = {p["id"] for p in particles if p["family"] == family}
        old_title, new_key, new_title = titles[folder]
        specs.extend([(family, new_key, new_title, second / folder, targets, False),
                      (family, folder, old_title, first / folder, targets, False)])
    all_targets = {p["id"] for p in particles}
    specs.extend([
        ("Independent checks", "shared_frames", "Polarizations without a shared frame", second / "shared_frames",
         {"gluon","photon","e","mu","tau","u","d","c","s","t","b"}, True),
        ("Independent checks", "momentum", "Momentum and colour", first / "momentum", all_targets, True),
        ("Independent checks", "sphere_replication", "Held sphere addresses", first / "sphere_replication",
         {"nu-e","nu-mu","nu-tau"}, True),
    ])
    studies = []
    for family, key_name, title, base, expected, shared in specs:
        row = json.loads((base / "atlas.json").read_bytes())
        if set(row["targets"]) != expected or len(row["targets"]) != len(expected):
            raise ValueError(f"Inconsistent targets for the {family} hypothesis test")
        strings = ("question", "readout", "result", "implication", "scope", "remaining")
        if not all(isinstance(row.get(k), str) and row[k].strip() for k in strings):
            raise ValueError(f"Incomplete observer record in {key_name}")
        if not isinstance(row["alternatives"], list) or len(row["alternatives"]) < 2 or not all(
                isinstance(s, str) and s.strip() for s in row["alternatives"]):
            raise ValueError(f"Competing predictions missing in {key_name}")
        files = [(base / "README.md", "Report"), (base / "results.json", "Detector records")]
        for path in sorted(base.iterdir()):
            if path.suffix == ".lean":
                files.append((path, path.name))
            elif path.stem.lower() in {"protocol", "preregistration"}:
                files.append((path, "Frozen protocol"))
            elif path.stem.lower().endswith("_protocol"):
                files.append((path, "Held test protocol"))
            elif path.stem.lower() in {"bookings", "held_cells"}:
                files.append((path, "Archived bookings"))
            elif path.name in {"SPECIMEN_CONTROL.md", "pulses.json", "native_reference.json.gz"}:
                extra = {"SPECIMEN_CONTROL.md": "Specimen control protocol", "pulses.json": "Forward seam pulse program",
                         "native_reference.json.gz": "Complete held reference counts (gzip)"}
                files.append((path, extra[path.name]))
        keys = []
        for path, label in files:
            if not path.is_file():
                raise ValueError(f"Missing hypothesis evidence {path}")
            key = f"hyp_{key_name}_{path.stem.lower()}"
            SOURCES[key] = (label + " · " + title, path)
            keys.append(key)
        study = {**row, "key": key_name, "title": title, "family": family, "shared": shared, "sources": keys}
        if key_name == "sphere_replication":
            study["recurrence"] = recurrence_by_exposure(json.loads((base / "results.json").read_bytes()))
        if key_name == "shared_frames":
            data = json.loads((base / "results.json").read_bytes())
            study["frames"] = shared_frame_readouts(data)
            study["referenceCells"] = data["native_reference"]["levels"]
        studies.append(study)
    return studies


def observer_metrology(targets):
    base = OPENWAVE / "observer_metrology"
    standards = json.loads((base / "continuum.json").read_bytes())
    if set(standards["targets"]) != targets:
        raise ValueError("Continuum references and candidate inventory differ")
    for tag, row in standards["targets"].items():
        if row["source"] not in standards["sources"] or not all(row.get(k) for k in ("charge", "value", "quantity", "interpretation")):
            raise ValueError(f"Incomplete continuum comparator for {tag}")
    for source in standards["sources"].values():
        if urlsplit(source["url"]).scheme != "https":
            raise ValueError("Invalid reference link")
    studies = []
    for module in STUDIES:
        folder = base.joinpath(*module.split("."))
        key = folder.name
        card = json.loads((folder / "atlas.json").read_bytes())
        enrolled = card["targets"]
        if not enrolled or len(set(enrolled)) != len(enrolled) or not set(enrolled) <= targets:
            raise ValueError(f"Unknown or repeated measured particle in {key}")
        if not all(isinstance(card.get(k), str) and card[k].strip() for k in ("title", "question", "readout", "result", "scope", "remaining")):
            raise ValueError(f"Missing instrument description for {key}")
        if not card["rows"] or not all(all(isinstance(row.get(k),str) and row[k].strip() for k in ("label", "measurement", "interpretation")) for row in card["rows"]):
            raise ValueError(f"Incomplete measurement in {key}")
        names = {"README.md":"Experiment", "PROTOCOL.md":"Protocol", "results.json":"Results", "__main__.py":"Replay"}
        if key == "electron_spin":
            names["angular.py"] = "Spatial rotations and higher-spin controls"
        if key == "electron_inertia":
            names.update({"detector.py": "Displacement and grating detectors",
                          "comparison.json": "Holdout mass and ratio comparisons",
                          "comparison.py": "Post-acquisition physical comparison",
                          "UNPOLARIZED.md": "Mass from an unbiased incoming rail",
                          "unpolarized.json": "Randomized-input masses and intervals",
                          "unpolarized.py": "Two-lag sign detector",
                          "rebooking/README.md": "Fresh bookings and reference orientation",
                          "rebooking/PROTOCOL.md": "Fresh-booking protocol",
                          "rebooking/results.json": "Calibration transfer results",
                          "rebooking/counts.json.gz": "All fresh stock counts",
                          "rebooking/__main__.py": "Repeat the calibration"})
        if key == "electron_identity":
            names.update({"instrument.py": "Two-endpoint coincidence meter", "holdout.py": "Held archive census",
                          "holdout_results.json": "Counts and bounds across eligible bonds",
                          "CellCharge.md": "Which joint charges can the complete cell conserve?",
                          "algebra.json": "Isolated rotation checks", "universal.py": "Replay the cell charge checks"})
        if key == "field":
            names.update({"live.py": "Live comparison and phase detectors", "live_results.json": "Live receiver results"})
        if key == "z_resonance":
            names.update({"instrument.py": "Frequency-selective source and receiver",
                          "sector.py": "Compensated sector control", "sector_results.json": "Compensated sector readings"})
        for p in sorted(folder.iterdir()):
            if p.suffix == ".lean" or p.suffixes[-2:] == [".json", ".gz"] or p.name.endswith("_PROTOCOL.md"):
                names.setdefault(p.name, p.name)
            elif p.name.endswith(".frozen.txt"):
                names[p.name] = "Original acquisition text · " + p.name.split(".")[0]
        evidence = []
        for name, title in names.items():
            path = folder / name
            if not path.is_file():
                raise ValueError(f"Missing measurement source {path}")
            source_key = "meter_" + key + "_" + name.replace("/", "_").replace(".", "_").lower()
            SOURCES[source_key] = (title + " · " + card["title"], path)
            evidence.append(source_key)
        study = {**card, "key": key, "sources": evidence}
        if key == "antimatter":
            evidence.extend(("ow08_status", "ow08_fixed_receiver", "ow08_orbital_exchange", "ow08_full_packet"))
            sample = json.loads((folder / "results.json").read_bytes())
            study["pairRecords"] = {k: sample[k] for k in ("summary", "labs", "stops", "shots")}
            study["related"] = ["decay_products", "conserved_charge", "electron_identity"]
            closure = OPENWAVE / "row_08/charge_closure"
            study["pairChargeClosure"] = json.loads((closure / "results.json").read_bytes())["summary"]
            for filename in ("README.md", "PROTOCOL.md", "results.json", "ChargeClosure.lean"):
                source_key = "pair_charge_" + filename.replace(".", "_").lower()
                SOURCES[source_key] = ("Pair charge attachment · " + filename, closure / filename)
                evidence.append(source_key)
            for filename in ("DESIGN.md", "PairRecords.lean"):
                path = OPENWAVE / "row_08" / filename
                source_key = "pair_" + path.stem.lower()
                SOURCES[source_key] = ("Conjugate pair · " + filename, path)
                evidence.append(source_key)
            location=OPENWAVE / "row_08/particle_hole"
            sample=json.loads((location / "results.json").read_bytes())
            study["particleHole"]={"summary":sample["summary"],"labs":[{
                "original_starts":lab["original_starts"],
                "events":lab["sufficient_neutral_departure_events"]} for lab in sample["labs"]]}
            for filename in ("README.md", "PROTOCOL.md", "PROOF.md", "results.json", "ParticleHole.lean", "attachment.py", "phase.py", "REVIEW.md"):
                source_key="particle_hole_"+filename.replace(".","_").lower()
                SOURCES[source_key]=("Native charged-defect removal · "+filename,location / filename)
                evidence.append(source_key)
            location=OPENWAVE / "row_08/modal_attachment"
            sample=json.loads((location / "results.json").read_bytes())
            study["modalAttachment"]={"profiles":sample["exact_profiles"],"labs":sample["labs"]}
            for filename in ("README.md", "PROTOCOL.md", "results.json", "ModalAttachment.lean"):
                source_key="modal_attachment_"+filename.replace(".","_").lower()
                SOURCES[source_key]=("Canonical mode attachment · "+filename,location / filename)
                evidence.append(source_key)
            location=OPENWAVE / "row_08/recipient_chronometry"
            sample=json.loads((location / "results.json").read_bytes())
            study["recipientClocks"]={"summary":sample["summary"], "contexts":sample["operator_audit"],
                "labs":[lab["readings"] for lab in sample["labs"]]}
            for filename in ("README.md", "PROTOCOL.md", "results.json", "ClockContext.lean", "REVIEW.md", "REVIEW.json"):
                source_key="recipient_clocks_"+filename.replace(".","_").lower()
                SOURCES[source_key]=("Source/recipient native clock contexts · "+filename,location / filename)
                evidence.append(source_key)
            location=OPENWAVE / "row_08/observer_time"
            sample=json.loads((location / "results.json").read_bytes())
            study["sourceObserverTime"]={"audit":sample["structural_audit"],
                "labs":[{"rates":lab["common_clock_gap_rates"], "clock":lab["shared_event_clock_calibration"]}
                        for lab in sample["labs"]]}
            for filename in ("README.md", "DESIGN.md", "PROOF.md", "results.json", "ObserverTime.lean", "REVIEW.md", "REVIEW.json"):
                source_key="observer_time_"+filename.replace(".","_").lower()
                SOURCES[source_key]=("Native source observer-time group · "+filename,location / filename)
                evidence.append(source_key)
            location=OPENWAVE / "row_08/matched_clock_wire"
            sample=json.loads((location / "results.json").read_bytes())
            study["matchedClockWire"]={"summary":sample["summary"], "timeAttachment":sample["same_source_time_attachment"],
                "labs":[{level:{k:v for k,v in bank.items() if k not in ("draws","signed_retry_examples")}
                         for level,bank in lab["all_start_collection"].items()} for lab in sample["labs"].values()]}
            for filename in ("README.md", "PROTOCOL.md", "results.json", "MatchedWire.lean", "REVIEW.md", "REVIEW.json"):
                source_key="matched_wire_"+filename.replace(".","_").lower()
                if filename.startswith("REVIEW."):
                    review_folder = REVIEW_PACKETS / "row_08_submission/evidence/row_08/matched_clock_wire"
                    SOURCES[source_key] = ("Frozen source/time/wire review · " + filename, review_folder / filename)
                else:
                    SOURCES[source_key] = ("Same-pair matched-clock export · " + filename, location / filename)
                evidence.append(source_key)
        if key == "decay_products":
            evidence.append("ow09_full_packet")
            study["decayProducts"] = json.loads((folder / "results.json").read_bytes())["charts"]
            study["related"] = ["antimatter", "neutrino", "electron_roles"]
            closure = OPENWAVE / "row_09/product_intertwiner"
            study["productSourceTransfer"] = json.loads((closure / "results.json").read_bytes())["summary"]
            for filename in ("README.md", "PROTOCOL.md", "results.json", "RecordTransfer.lean"):
                source_key = "product_transfer_" + filename.replace(".", "_").lower()
                SOURCES[source_key] = ("Same-source product maps · " + filename, closure / filename)
                evidence.append(source_key)
            contact = OPENWAVE / "row_09/native_energy_transfer"
            sample = json.loads((contact / "results.json").read_bytes())
            study["nativeContact"] = {k: sample[k] for k in ("summary", "labs", "transport_mechanism")}
            for filename in ("README.md", "PROTOCOL.md", "PROOF.md", "results.json", "TransferLedger.lean", "INPUT.json", "verify.py"):
                source_key = "native_contact_" + filename.replace(".", "_").lower()
                SOURCES[source_key] = ("Retained-contact energy transfer · " + filename, contact / filename)
                evidence.append(source_key)
            for folder, field, proof in (("phase_transport", "nativePhase", "PhaseRecords.lean"),
                                         ("coulomb_source", "nativeCoulomb", "SourceRecords.lean"),
                                         ("full_sign_shell", "nativeShell", "FullSign.lean")):
                location=OPENWAVE / "row_09" / folder
                sample=json.loads((location / "results.json").read_bytes())
                if folder in ("phase_transport", "full_sign_shell"):
                    study[field]=[{"seed":lab["seed"],"summary":lab["summary"]} for lab in sample["labs"]]
                else:
                    study[field]=[{"seed":lab["seed"],"sectors":{
                        sector:{k:v for k,v in row.items() if k.endswith("_99")}
                        for sector,row in lab["sectors"].items()}} for lab in sample["labs"]]
                for filename in ("README.md", "DESIGN.md", "results.json", proof, "REVIEW.md"):
                    source_key=folder+"_"+filename.replace(".","_").lower()
                    SOURCES[source_key]=(folder.replace("_"," ")+" · "+filename,location / filename)
                    evidence.append(source_key)
            for subfolder, field, proof in (("envelope_echo", "nativeEnvelope", "EchoRecords.lean"),
                                             ("guide_energy", "guideEnergy", "GuideEnergy.lean")):
                location=OPENWAVE / "row_09" / subfolder
                sample=json.loads((location / "results.json").read_bytes())
                if subfolder == "envelope_echo":
                    study[field]={"summary":sample["summary"], "calibrations":[
                        {key:{k:v for k,v in row.items() if k.endswith("_99")}
                         for key,row in lab["local_calibrations"].items()} for lab in sample["labs"]]}
                else:
                    study[field]={"audits":sample["operator_audits"], "labs":[
                        [{"size":p["size"], "summary":p["summary"]} for p in lab["panels"]]
                        for lab in sample["labs"]]}
                for filename in ("README.md", "DESIGN.md", "results.json", proof, "REVIEW.md", "REVIEW.json"):
                    source_key=subfolder+"_"+filename.replace(".","_").lower()
                    SOURCES[source_key]=(subfolder.replace("_"," ")+" · "+filename, location / filename)
                    evidence.append(source_key)
            location=OPENWAVE / "row_09/positive_branch"
            sample=json.loads((location / "results.json").read_bytes())
            study["nativeBranch"]={"commutator":sample["source_clock_generator_commutator_residual"],
                "labs":[{"mu":lab["axial_blank_trace_calibration"]["mu_interval_99"],
                         "readings":{key:panel["reading"] for key,panel in lab["panels"].items()}}
                        for lab in sample["labs"]]}
            for filename in ("README.md", "DESIGN.md", "results.json", "SourceBranch.lean", "REVIEW.md", "REVIEW.json"):
                source_key="positive_branch_"+filename.replace(".","_").lower()
                SOURCES[source_key]=("Actual source and signed branch · "+filename,location / filename)
                evidence.append(source_key)
            location=OPENWAVE / "row_09/current_attachment"
            sample=json.loads((location / "results.json").read_bytes())
            study["actualCurrent"]={"labs":[{"seed":lab["seed"],"current":lab["source_minus_host_current"],"voltage":lab["source_minus_host_voltage"],"ordinary":lab["ordinary_source_minus_host_voltage"]} for lab in sample["labs"]]}
            location_inertia=OPENWAVE / "row_09/weak_inertia"
            inertia=json.loads((location_inertia / "results.json").read_bytes())
            study["transportInertia"]={"summary":inertia["summary"],"labs":[{level:{"ratios":row["same_rod_time_inertial_mass_ratio_intervals_99"],"heavy":{w:p["ratio_to_fixed_reference_interval_99"] for w,p in row["controls"].get("same_weak_source_eight_native_turns",{}).get("panels",{}).items()}} for level,row in lab.items()} for lab in inertia["labs"].values()]}
            for subfolder,proof in (("current_attachment","CurrentAttachment.lean"),("weak_inertia","WeakInertia.lean")):
                location=OPENWAVE / "row_09" / subfolder
                for filename in ("README.md","DESIGN.md","results.json",proof,"REVIEW.md","REVIEW.json"):
                    source_key=subfolder+"_"+filename.replace(".","_").lower()
                    SOURCES[source_key]=(subfolder.replace("_"," ")+" · "+filename,location / filename)
                    evidence.append(source_key)
        if key == "electron_roles":
            sample = json.loads((folder / "results.json").read_bytes())
            study["rolePanels"] = sample["panels"]
            study["roleRecoil"] = sample["after_decoding"]
            study["related"] = ["electron_inertia", "electron_spin", "electron_identity"]
        if key == "electron_spin":
            sample = json.loads((folder / "results.json").read_bytes())
            study["spinReadings"] = [{
                arm: {k: row[k] for k in ("doublet_weight", "full_turn", "mean_72_degrees", "held_36_degrees")}
                for arm, row in lab["rotations"].items()} for lab in sample["labs"]]
            study["spinField"] = [{arm: {k: row[k] for k in ("charge_in_loop_units", "local_spin_gain")}
                                   for arm, row in lab["field"].items()} for lab in sample["labs"]]
            study["related"] = ["electron_roles", "electron_identity", "electron_inertia"]
        if key == "electron_inertia":
            sample = json.loads((folder / "results.json").read_bytes())
            randomized = json.loads((folder / "unpolarized.json").read_bytes())
            comparison = json.loads((folder / "comparison.json").read_bytes())
            bookings = json.loads((folder / "rebooking/results.json").read_bytes())
            forward = json.loads((OPENWAVE / "row_02/one_anchor/results.json").read_bytes())
            local = json.loads((OPENWAVE / "row_02/retained_stock/results.json").read_bytes())
            study["motionLabs"] = sample["motion"]
            study["randomMotion"] = randomized["motion"]
            study["motionRatios"] = comparison["labs"]
            study["referenceRatio"] = comparison["physical_electron_to_muon"]
            study["rebookedMass"] = bookings["cases"]
            study["forwardAnchor"] = forward["anchor_MeV"]
            study["middleForecasts"] = forward["predictions"]
            study["locatedDaughters"] = {
                lab: {chart: {c["mode"]: c["middle_MeV_with_0p511_terminal"] for c in settings["cohorts"]
                              if c["mode"] in {"common", "permuted_selector", "common_turn"}
                              and c["sharp_kick_sign"] == 1 and not c["intermediate_position_read"]}
                      for chart, settings in station["charts"].items()}
                for lab, station in local["stations"].items()}
            for directory, title in (("one_anchor", "OW-02 forward 511 keV anchor"),
                                     ("charged_localization", "OW-02 same-source spatial localization"),
                                     ("charged_localization/window_transfer", "OW-02 release of all compact packets"),
                                     ("retained_stock", "OW-02 weighing a localized daughter after four ticks")):
                for filename in ("README.md", "results.json"):
                    path = OPENWAVE / "row_02" / directory / filename
                    if not path.is_file():
                        raise ValueError(f"Missing electron benchmark evidence {path}")
                    label = f"electron_{directory.replace('/', '_')}_{path.stem.lower()}"
                    SOURCES[label] = (title + (" · readings" if filename.endswith("json") else ""), path)
                    evidence.append(label)
            study["related"] = ["electron_roles", "electron_spin", "mass"]
        if key == "electron_identity":
            study["related"] = ["electron_roles", "conserved_charge"]
            sample = json.loads((folder / "results.json").read_bytes())
            study["bondBench"] = {level["level"]: level["labs"] for level in sample["levels"]}
            study["bondError"] = sample["odd_weight_error"]
        if key == "weak":
            study["related"] = ["w_resonance", "z_resonance", "conserved_charge"]
        if key == "conserved_charge":
            study["related"] = ["electron_identity", "w_resonance"]
            sample = json.loads((folder / "results.json").read_bytes())
            study["chargeRanks"] = [
                [{menu: {k: v for k, v in row.items() if k != "singular_values"} for menu, row in port.items()}
                 for port in lab["ports"]] for lab in sample["labs"]
            ]
        if key == "w_resonance":
            sample = json.loads((folder / "results.json").read_bytes())
            study["wTransfer"] = []
            for lab in sample["labs"]:
                readings = {arm: values["seventh_stop"] for arm, values in lab.items()
                            if isinstance(values, dict) and "seventh_stop" in values}
                readings["stop_live"] = lab["stop_clock"]["source_dependent"]
                readings["stop_independent"] = lab["stop_clock"]["independent_comparison_stocks"]
                study["wTransfer"].append(readings)
        if key == "z_resonance":
            sample = json.loads((folder / "results.json").read_bytes())
            study["zScans"] = sample["chart"]
        if key == "field":
            sample = json.loads((folder / "live_results.json").read_bytes())
            study["liveField"] = {row["level"]: [
                {arm: {k: lab[arm][k] for k in ("determinant_interval", "max_abs_clamp_forecast_error")}
                 for arm in ("biased", "homogeneous", "pinch")} | {"phase": lab["phase"]["contrasts"]}
                for lab in row["labs"]] for row in sample["levels"]}
        if key == "mass":
            sample = json.loads((folder / "results.json").read_bytes())
            study["optics"] = []
            for lab in sample["labs"]:
                ports = {}
                for port, row in lab["ports"].items():
                    scans = {k.split("/")[1]: {f: scan[f] for f in ("brightest_reflected", "brightest_original_starts", "recoil_momentum", "energy_transfer", "finite_mass")}
                             for k, scan in row["optical"].items() if k.startswith("moving/")}
                    if scans:
                        ports[port] = {"scans": scans, "bookings": len(row["booked_services"])}
                study["optics"].append(ports)
        if key == "charge":
            sample = json.loads((folder / "results.json").read_bytes())
            study["impulses"] = [{name: {contact: entry["calibrated"] for contact, entry in settings.items()}
                                  for name, settings in lab["force"].items()} for lab in sample["labs"]]
        if key == "charge_radius":
            sample = json.loads((folder / "results.json").read_bytes())
            study["radii"] = [{"levels": lab["levels"], "fm2": lab["level_13_physical"]} for lab in sample["labs"]]
            study["points"] = sample["point_test"]
        if key == "colour":
            sample = json.loads((folder / "results.json").read_bytes())
            study["colourRuns"] = [{s: {menu: result["ratios"] for menu, result in row["menus"].items()} for s, row in lab.items()} for lab in sample["labs"]]
        studies.append(study)
    if set().union(*(set(card["targets"]) for card in studies)) != targets:
        raise ValueError("A particle lacks a linked measurement")
    findings = json.loads((base / "candidate_records.json").read_bytes())
    if set(findings) != targets or not all(row.get("assessment") and row.get("energy") for row in findings.values()):
        raise ValueError("Incomplete particle energy or identification measurement")
    return {"studies": studies, "continuum": standards, "findings": findings}


def electron_review_archive(record, directory, row_id):
    name = directory / f"{row_id}.zip"
    archived = Path(record["archive"])
    archive = REVIEW_PACKETS / name
    if archived not in (Path("openwave/mamenas_visser") / name, archive.relative_to(RER)) or not archive.is_file():
        raise ValueError(f"Missing staged review archive for {row_id} in {directory}")
    return archive


def electron_openwave():
    criteria = json.loads((MODEL / "evaluation/openwave_criteria.json").read_bytes())
    group = next(g for g in criteria["groups"] if g["id"] == "openwave")
    grades = json.loads((OPENWAVE / "assessments.json").read_bytes())
    preparation = OPENWAVE / "electron_submission"
    delivery = preparation / "DELIVERY.json"
    packages = json.loads(delivery.read_bytes())["rows"] if delivery.is_file() else {}
    followup = OPENWAVE / "electron_followup/DELIVERY.json"
    revisions = json.loads(followup.read_bytes())["rows"] if followup.is_file() else {}
    latest = OPENWAVE / "electron_closure/DELIVERY.json"
    closures = json.loads(latest.read_bytes())["rows"] if latest.is_file() else {}
    current = OPENWAVE / "electron_observations/DELIVERY.json"
    observations = json.loads(current.read_bytes())["rows"] if current.is_file() else {}
    transport = OPENWAVE / "electron_transport/DELIVERY.json"
    transports = json.loads(transport.read_bytes())["rows"] if transport.is_file() else {}
    rows = []
    for criterion in group["criteria"]:
        if criterion["domain"] != "PARTICLE - ELECTRON":
            continue
        row_id = criterion["id"]
        assessment = grades[row_id]
        measurement = assessment["demonstrated_measurement"]
        path = RER / measurement["source"]
        if not path.is_relative_to(OPENWAVE) or not path.is_file():
            raise ValueError(f"Missing law-specific electron evidence for {row_id}")
        key = "electron_" + row_id.lower()
        SOURCES[key] = (row_id + " · " + measurement["label"], path)
        sources = [key]
        row_dir = OPENWAVE / ("row_" + row_id.removeprefix("OW-"))
        review_dir = Path(row_dir.name)
        if row_id in packages:
            archive = electron_review_archive(packages[row_id], review_dir, row_id)
            SOURCES[key + "_download"] = (f"Download {row_id} review packet (.zip)", archive)
            SOURCES[key + "_checklist"] = (f"{row_id} submission checklist", row_dir / "submission/CHECKLIST.md")
            sources.extend((key + "_download", key + "_checklist"))
        if row_id in revisions:
            archive = electron_review_archive(revisions[row_id], review_dir / "followup_01", row_id)
            SOURCES[key + "_followup_download"] = (f"Download {row_id} follow-up packet (.zip)", archive)
            sources.insert(0, key + "_followup_download")
        if row_id in closures:
            archive = electron_review_archive(closures[row_id], review_dir / "closure_01", row_id)
            SOURCES[key + "_closure_download"] = (f"Download {row_id} preceding closure packet (.zip)", archive)
            sources.insert(0, key + "_closure_download")
        if row_id in observations:
            archive = electron_review_archive(observations[row_id], review_dir / "observations_01", row_id)
            SOURCES[key + "_observations_download"] = (f"Download preceding {row_id} source-matched packet (.zip)", archive)
            sources.insert(0, key + "_observations_download")
            if row_id in {"OW-05", "OW-06", "OW-07"}:
                sources.insert(1, "electron_shell_charge")
        if row_id in transports:
            archive = electron_review_archive(transports[row_id], review_dir / "transport_01", row_id)
            SOURCES[key + "_transport_download"] = (f"Download current {row_id} packet (.zip)", archive)
            sources.insert(0, key + "_transport_download")
        for relative in assessment["evidence"]:
            evidence = RER / relative
            if (evidence.name in {"README.md", "PAIR_WORK.md"} and evidence.is_relative_to(row_dir)
                    and evidence != path and evidence.parent != row_dir):
                title = evidence.read_text(encoding="utf-8").splitlines()[0].removeprefix("# ")
                label = key + "_study_" + "_".join(evidence.relative_to(row_dir).with_suffix("").parts)
                SOURCES[label] = (title, evidence)
                sources.append(label)
                continue
            if evidence.parent != path.parent or evidence.suffix not in {".lean", ".gz", ".json"}:
                continue
            if not evidence.is_file():
                raise ValueError(f"Missing {row_id} evidence {relative}")
            label = key + "_" + evidence.name.replace(".", "_").lower()
            kind = "Finite proof" if evidence.suffix == ".lean" else "Study data"
            SOURCES[label] = (f"{kind} · {evidence.name}", evidence)
            sources.append(label)
        rows.append({"id": row_id, "title": criterion["title"], "criterion": criterion["requires"],
                     "grade": assessment["status"].capitalize(), "note": assessment["note"],
                     "source": key, "sources": sources})
    if [row["id"] for row in rows] != [f"OW-{i:02d}" for i in range(1, 8)]:
        raise ValueError("Incomplete electron benchmark")
    return rows


def catalogue():
    patterns = read("patterns")
    census = read("activity")
    word_index = {w:i for i,w in enumerate(census["shapes"])}
    shapes = {r["word"]: r for r in read("shapes")["shapes"]}
    carrier = cell()
    faces = carrier.faces()
    lookup = {}
    for entry in patterns["shapes"]:
        word = entry["word"]
        for level, cut in entry["levels"].items():
            count, active, *_ = census["levels"][level]["shape_counts"][word_index[word]]
            if count != cut["cells"]:
                raise ValueError("Repair counts and sphere exposures have different populations")
            cut["active_seams"] = active
        geometry = shapes[word]
        entry["unlike"] = geometry["unlike_seams"]
        entry["aperture"] = geometry["ports_resolving_hidden_orientation"]
        entry["face_marks"] = [sum(word[port] == "1" for port in face) for face in faces]
        marked = [p for p, bit in enumerate(word) if bit == "1"]
        for turn in rotations():
            rotated = sum(1 << turn[p] for p in marked)
            lookup[rotated] = word
    if len(lookup) != 4096 or Counter(lookup.values()) != {w: v["orientations"] for w, v in shapes.items()}:
        raise ValueError("Rotated addresses disagree with the protected shape catalogue")
    records = read("particles")
    mass = read("mass_catalogue")
    particle_rows = records["species"] + records["composite_candidates"]
    if set(mass["targets"]) != {r["id"] for r in particle_rows} or set(mass["families"]) != {r["family"] for r in particle_rows}:
        raise ValueError("Particle and mass catalogues cover different targets")
    assignments = particle_assignments({r["id"] for r in particle_rows})
    mass["symmetries"].append(json.loads((FAMILY / "assignments/angular/symmetry.json").read_bytes()))
    return {
        "researchRoutes": {
            route: {"status": "active" if route == "structural" else "hold", "url": planning.route_url(route, False)}
            for route in planning.ROUTES
        },
        "assignments": assignments, "particleMap": particle_map(set(assignments)),
        "properties": particle_properties(set(assignments)),
        "hypotheses": particle_hypotheses(particle_rows),
        "metrology": observer_metrology(set(assignments)), "electronRows": electron_openwave(),
        "reverseMass": json.loads((FAMILY / "electron_prediction/atlas.json").read_bytes()),
        "terminalNeutralMass": read("terminal_neutral_data"),
        "freeRecoilPhase": json.loads((OPENWAVE / "row_02/recoil_interference/results.json").read_bytes())["summary"],
        "singletonWork": json.loads((OPENWAVE / "row_02/singleton_removal/results.json").read_bytes()),
        "restMass": read("rest_mass_data"),
        "gravityMass": json.loads((FAMILY / "assignments/gravity_mass/atlas.json").read_bytes()),
        "mass": mass, "shapes": patterns["shapes"], "levels": {k: v["cells"] for k, v in patterns["levels"].items()},
        "lookup": [lookup[n] for n in range(4096)], "vertices": port_vectors()[0].tolist(),
        "edges": carrier.seams, "faces": faces, "roleColumns": patterns["port_orbit_columns"],
        "particles": particle_rows,
        "familyStudies": json.loads((FAMILY / "families.json").read_bytes()), "effort": read("effort"),
        "conjugates": records["conjugate_and_signed_channels"], "measure": measurements(records),
        "activation": read("activation")["levels"], "controls": read("intervention"),
        "survey": read("observer")["catalogue"],
        "sourceTitles": {
            key: title for key, (title, path) in SOURCES.items()
            if path.suffix != ".zip" or has_zip(path)
        },
    }


def has_zip(path):
    """A source checkout can contain the Git LFS pointer in place of its archive."""
    if not path.is_file():
        return False
    with path.open("rb") as source:
        return source.read(4) == b"PK\x03\x04"


class AtlasHandler(BaseHTTPRequestHandler):
    def serve(self, body):
        path = urlsplit(self.path).path.removeprefix("/")
        if path == "catalogue.json":
            content, kind = self.server.catalogue, "application/json"
        elif path in {"planning", "planning.svg"} or path.startswith("planning/"):
            endpoint = {"planning": "structural", "planning/": "structural", "planning.svg": "smart.svg"}.get(
                path, path.removeprefix("planning/")
            )
            route = endpoint.removesuffix(".svg")
            if route not in planning.ROUTES or endpoint == "structural.svg":
                self.send_error(404)
                return
            if route == "structural":
                content, kind = planning.page(route, {}, {}).encode(), "text/html"
            elif endpoint.endswith(".svg"):
                grades = planning.read_assessments(OPENWAVE)
                content, kind = planning.diagram(route, grades).encode(), "image/svg+xml"
            else:
                grades = planning.read_assessments(OPENWAVE)
                content, kind = planning.page(route, grades, planning.read_row_titles(OPENWAVE)).encode(), "text/html"
        elif path in STATIC:
            filename, kind = STATIC[path]
            content = (HERE / "dist" / filename).read_bytes()
        elif path.startswith("sources/") and path[8:] in SOURCES:
            source = SOURCES[path[8:]][1]
            if source.suffix == ".zip" and not has_zip(source):
                self.send_error(404)
                return
            kind = {".json": "application/json", ".png": "image/png", ".gz": "application/gzip",
                    ".zip": "application/zip"}.get(source.suffix, "text/plain")
            content = source.read_bytes()
        else:
            self.send_error(404)
            return
        self.send_response(200)
        self.send_header("Content-Type", kind + ("; charset=utf-8" if kind.startswith("text/") or kind == "application/json" else ""))
        if kind == "application/zip":
            self.send_header("Content-Disposition", f'attachment; filename="{source.name}"')
        self.send_header("Content-Length", str(len(content)))
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Cache-Control", "no-cache")
        self.end_headers()
        if body:
            self.wfile.write(content)

    def do_GET(self):
        self.serve(True)

    def do_HEAD(self):
        self.serve(False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=8765)
    args = parser.parse_args()
    for key, row in planning.read_assessments(OPENWAVE).items():
        measurement = row["demonstrated_measurement"]
        SOURCES["plan_" + key] = (measurement["label"], RER / measurement["source"].partition("#")[0])
    data = json.dumps(catalogue(), ensure_ascii=False, separators=(",", ":")).encode()
    with ThreadingHTTPServer(("127.0.0.1", args.port), AtlasHandler) as server:
        server.catalogue = data
        print(f"Mamenas–Visser observer atlas at http://127.0.0.1:{server.server_port}/", flush=True)
        server.serve_forever()


if __name__ == "__main__":
    main()
