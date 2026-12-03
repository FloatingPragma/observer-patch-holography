# Can observers distinguish three charged leptons by relative entropy?

Reciprocal Seam supplies a charge-compatible lower weak branch and named surface footprints. The published detector records carry no independent electron, muon or tau label. The particle paper identifies a rank-three cell band whose gap observers can read as a clock. Using that band as a generation index on propagating matter requires a separate measurement. The three-species matrix of relative entropies therefore has no measured entries. [Particle paper, family factor](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex) · [V3 charged branch and mass criteria](../OBSERVED_EXCITATIONS.md)

Both current smaller Level 202 cuts have three-mark faces with an authenticated corrected lower-Z reading. The position probabilities of all three Fourier characters on those faces are exactly equal. Two candidate balanced responses with different spectra therefore give the same sharp electric histogram, also on a face with nonuniform recorded electrode readings. [Current electric census and comparator](../openwave/flux_settling_20261203/small_slice_leptons/README.md)

## Three footprint classes on a common detector

The Level 202 census includes three preselected charge-compatible examples. Dipole 4391485517, balanced path 4290841757 and path with internal face sum 4290827250 each have one archived lower reading and zero upper readings. Their independently repeated lower-tag charge estimates are −0.9947, −0.9991 and −0.9926 in units of the code charge. The three IDs name surface geometries. Each class can also deliver the upper weak sign. [Atlas census and individual records](https://github.com/muellerberndt/experiments/blob/cb009b55990f7623953bcabe39a85128ebb94e66/reciprocal-seam-defects.html) · [Added signed charge measurements](charge-shape-panel.json)

For a comparison of whole cohorts, select by footprint shape before reading the detector. One observation here is a third observer's linked, corrected weak-Z reading. Write its empirical probabilities as \(P=(p_-,p_+)\). Directed relative entropy is \(D(P\Vert Q)=\sum_y P_y\ln(P_y/Q_y)\). The symmetric Jensen–Shannon divergence is the mean of \(D(P\Vert M)\) and \(D(Q\Vert M)\) with \(M=(P+Q)/2\). All table entries use nats. [Executable and two-board receipt](family_entropy.py) · [All count tables and directed comparisons](family-entropy.json)

| Level 202 classes, A and B | Lower / upper on A | Lower / upper on B | D(A‖B) | D(B‖A) | Jensen–Shannon |
|---|---:|---:|---:|---:|---:|
| Dipole · balanced path | 10,647 / 10,688 | 863 / 847 | 0.00006360 | 0.00006360 | 0.00001590 |
| Dipole · interior-mark path | 10,647 / 10,688 | 788 / 842 | 0.00048722 | 0.00048704 | 0.00012178 |
| Balanced path · interior-mark path | 863 / 847 | 788 / 842 | 0.00090293 | 0.00090262 | 0.00022568 |

Both path classes contain two-edge examples. Restricting to exactly two marked edges gives a Jensen–Shannon divergence of **0.00015830 nats** on Level 202, from 801/791 and 646/685 lower/upper readings. A sign predictor trained separately on the three common shapes on Level 13 lost **2.660 total log-score nats** against one pooled prediction on 24,675 held-out Level 202 readings. The sparse fourth shape contributes 13/12 on Level 202 and 0/1 on Level 13. These scores describe the two finite censuses. A fitted law for all sphere sizes would require independent seeds and treatment of spatial correlations. [Counts, size control and held-out test](family-entropy.json)

If the observation instead includes receipt availability, use one outcome per complete footprint. The five outcomes are no linked receipt, other axes only, lower only, upper only and both weak signs. For dipoles versus interior-mark paths the Level 202 Jensen–Shannon divergence rises to **0.00686735 nats**. Its directed path-to-dipole empirical KL is infinite because 20 interior-mark paths recorded both signs while zero dipoles did. A missing delivery censors the signed outcome. A zero empirical bin by itself gives no bound on its population probability. The common weak detector and the availability test answer different questions. [Footprint-level results](family-entropy.json)

The quantum relative entropy on the one-site code also has an exact answer. The aligned lower-Z projector \(P_-\) has rank one. For any input giving a successful lower read, the projected density is \(P_-\rho P_-/\mathrm{tr}(P_-\rho)=P_-\). Two successful lower tags therefore have **zero quantum relative entropy on that register**. Extra regional correlations, time evolution and a possible independent family register lie outside this calculation. [Registered effects and rank check](family_entropy.py)

Holding the lower charge tag fixed permits an independent comparison with added port detectors. Across 18,874,381 accepted readings at twelve matched bookings, the empirical information about footprint shape carried by the detector bit, conditional on board and signed command, was **0.00000456 bits per read**. The registered effect has the same probability on every prepared lower code state. These copies check the detector response for the stated bookings. A rest-frequency, recoil or decay measurement would distinguish possible generations sharing that code state. [Charge-panel executable](charge_shape_panel.py) · [Output and model assumptions](charge-shape-panel.json)

## What the three-line Interval Echo experiment can distinguish

A separate comparator does have three labelled preparations. The Interval Echo apparatus reverses each character output of a three-port reader, releases its vacancy on a twenty-cell federation, then reads twelve home addresses and one outside-home outcome. At one native time unit, the Jensen–Shannon divergences on those thirteen outcomes are **0.138192, 0.102084 and 0.079194 nats** for ports 0/7, 0/5 and 7/5 respectively. Each preparation has 4,194,304 reported trials. Grouping the same outcomes into character-space return versus elsewhere gives 0.003789, 0.003737 and less than 0.000001 nats. At zero time the ideal labelled reads are disjoint, giving directed KL infinity and Jensen–Shannon \(\ln 2\). At positive time a missing sampled bin can also produce an infinite empirical KL. The reader's prepared interference intensities reproduce the numerical lepton hierarchy at its declared phase. The free-release data identify three different responses of one vacancy under Interval Echo. A match to three v3 defect identities requires independent evidence. [Original apparatus](../../../experiments/interval_echo_lepton_register/README.md) · [Raw return counts and comparisons](family-entropy.json)

## A mass comparison on the three named footprints

Keep the three Level 202 component IDs above fixed before inspecting any frequency. For each component, identify the released lower tag at a receiving observer, retain a receipt connecting it to its formation, and compare the same excitation on two clocked paths. Reverse the signed port drive and balance its contribution to the phase. A common material reference and surveyed proper-time difference allow a test of the slope of excess phase against proper time. If the three slopes differ, a new receiver and a second path difference can test the ordering without fitting it again. A charged rest-mode assignment also predicts the energy increment at independently measured momentum. Such measurements would distinguish generations that agree on every lower-tag charge reading. The present component receipts establish the preparations and their weak readings. [Phase apparatus and path requirements](../openwave/row_02/VACANCY_INTERFEROMETER.md) · [Regional entropy insertion and mass-shell comparison](../openwave/row_02/ENTROPY_MASS.md)

## Reproduction

From the RER checkout with the sibling Atlas data directory available, run

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.particles.family_entropy --atlas-data /path/to/archived-v3-atlas --verify
python3 -B -m model.candidate_laws.reciprocal_seam.particles.charge_shape_panel --measurement /path/to/private-v3/property-measurements.json --verify
```

The first executable authenticates the supplied private v3 Atlas tables. The second checks the commissioned charge-meter receipt from that release. Each receipt records input hashes and the exact outcome alphabet.
