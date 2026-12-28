# Weighing a resting target with threshold clicks

**OW-02, OW-14 and OW-15.** Ada measures the deflection of an elastically scattered photon. Bea records whether the outgoing photon passes a detector setting that favours softer photons. By comparing a target with a reference electron at two measured angles, they can bracket its rest mass using only the ordering of three click fractions. They need neither an absolute photon energy nor a calibrated detector gain for this comparison. The 511 keV electron anchor supplies the mass unit. On level-indexed repair the target identities and the elastic recoil measurement remain open. [Finite implication](Comparator.lean) · [Native detector test](../../experiments/particle_identification/photon/angular_aperture/work/pulse_mixture/README.md)

### What the observers must measure

Identify the same freely resting target before and after an elastic event. Match the incoming and outgoing light records and measure their included angle in the target’s rest laboratory. Write \(t=1-\cos\theta\), \(m=Mc^2\) in energy units, and use the same photon energy convention throughout. Energy–momentum conservation for one null incident and one null outgoing four-momentum gives \(m(E-E')=EE't\). Equivalently,

$$ 1/E'=1/E+t/m . $$

A moving or bound target, an excited daughter, unrecorded radiation or momentum exchanged with the guide can spoil this identity. Prove the same dispersion and conservation hypotheses for the enrolled native signals. The terrestrial Compton formula provides the observable to compare. [On-shell recoil proof](../../experiments/particle_identification/joint/Recoil.lean) · [NBS energy–angle relation, Eq. 2-3](https://nvlpubs.nist.gov/nistpubs/Legacy/NSRDS/nbsnsrds29.pdf#page=33)

On a common finite ensemble let \(x_i=1/E_i\) and let \(w_i\) be its normalized weights. A soft detector has a nondecreasing acceptance \(h_i\) as a function of reciprocal outgoing energy. Index \(i\) may include a measured incident condition or a repeatable detector condition. For a fixed detector setting, all arms must share the same weights, conditions and response. Their click fraction is

$$ C(s)=\sum_i w_i h_i(x_i+s),\qquad s=t/m . $$

If one arm has a strictly higher fraction than another, its shift is larger. This follows term by term and also holds with a stepped or saturating detector. Equal counts alone can occur throughout a plateau. No assumption about which events are simultaneous in different observers’ laboratories enters the comparison.

### From an ordering to a mass

Use the reference electron at angles with \(0<t_-<t_+\). Suppose its two fractions strictly bracket that of another independently identified target at \(t_B>0\). Then

$$m_e\,t_B/t_+ < m_B < m_e\,t_B/t_-.$$

Apply the bracket separately to the proton and neutron. At one common positive angle, a higher soft fraction for the proton also implies \(m_p<m_n\). These are independent tests if the latter comparison is reserved. A mass interval inferred on the first beam forecasts the order on a **new beam**: for test setting \(t'_B\), compare a reference at shifts bracketing \(t'_B/m_B\) for every mass in the interval. With the same spectrum *within the new comparison*, the middle fraction must lie between the other two, allowing ties. The [exact example](check.py) recovers \(3<m_B/m_e<5\) from fractions ½, ¾ and 1. On another spectrum the held fractions are ¼, ½ and ¾. These numbers come from synthetic detector inputs.

**Required resolution.** As a design calculation, set the baryon angle to 90° and use exactly 0.511 MeV for the permitted electron anchor. For two measured reference settings to bracket the full mass interval inside the target's rounding bin, their angles must fall within the following ranges (with endpoints treated conservatively). This uses the published answers only to plan instrument resolution. A result must come from independent native angle scans and their held checks.

| OpenWave target | Electron angle span corresponding to the 0.1 MeV rounding bin |
| --- | --- |
| 938.3 MeV | 1.890973148° to 1.891073926° |
| 939.6 MeV | 1.889664502° to 1.889765070° |

A concrete two-target test uses \(t_B=1\) and the following dimensionless reference settings. At each pair, score all shots and require the low-angle electron fraction to lie **strictly below** the tagged target fraction and the high-angle electron fraction **strictly above** it, after all uncertainty allowances.

| Independent target tag | Electron \(t_-\) | Electron \(t_+\) | Implied mass range with exact settings, rounded outward (MeV) |
| --- | ---: | ---: | ---: |
| Proton | 0.00054458 | 0.00054462 | 938.26–938.34 |
| Neutron | 0.00054383 | 0.00054387 | 939.56–939.64 |

Either missing contrast defeats that target’s numerical inference. The settings select a falsifiable window. Only the observed ordering, or a theorem forcing it on independently identified native targets, can earn the prediction. These four target-dependent contrasts have yet to be obtained on this law. A blind sweep reporting the tightest resolved bounds without selecting a preferred mass is a further check.

If angle or anchor errors make the inferred mass interval larger, carry them through the interval endpoints. For example, for the lower mass bound use the smallest allowed anchor and test \(t_B\), and the largest allowed \(t_+\). To resolve the row, the two final intervals must lie inside their respective numerical tolerances. Disjoint broader intervals can already resolve the ordering.

### A comparison using only equal angles and counts

There is a second way to reach the numerical targets. Pass the same photon through a sequence of elastic scatterings, each at a **fresh, independently resting target** of the same species. Between observations the photon must preserve its energy in the common laboratory frame. If the included angle is the same on every scattering in both arms, each encounter adds the same angle factor divided by the target rest energy to reciprocal photon energy. After \(N\) test encounters the shift is \(Nt/m_B\). After \(K\) electron encounters it is \(Kt/m_e\). One only needs to establish that the angles agree and are nonzero. The common factor cancels from the inferred mass.

Fix \(K\). If the soft fraction after \(N\) test encounters is **below** the electron fraction and the fraction after \(N+1\) is **above** it, the proved interval is

$$m_e N/K < m_B < m_e(N+1)/K.$$

The following are sufficient independent experiments. All three fractions in each comparison must be measured on matched incident distributions.

| Tagged test species | Electron encounters | Test encounters below / above | Predicted mass interval using the 0.511 MeV anchor |
| --- | ---: | ---: | ---: |
| Proton | 7 | 12,853 / 12,854 | 938.269 to 938.342 MeV |
| Neutron | 6 | 11,032 / 11,033 | 939.55866… to 939.64383… MeV |

This exchanges the narrow-angle scan for a long, identified scattering history. Loss, secondary emission, intervening energy changes and acceptance conditional on survival must be bounded. Each target must be fresh or restored to the independently calibrated rest condition. A small angle bias between species multiplies the inferred mass by the ratio of their true angle factors and belongs in the error budget. A different source spectrum can be reserved for the held ranking. An ordinary service ticket alone does not certify one of these collisions. [Inductive and count comparison proofs](Comparator.lean) · [Exact count bounds](check.py)

### Source and detector controls

The incident distribution among *enrolled elastic scatters* must match. Identical source drives alone need not ensure this: the scattering probability and the selection of events may depend on energy, target, angle and detector state. One can use a repeatable narrow incident line, or compare within independently tagged input strata and give them the same weights. Verify elastic purity, missed events, angular spread and transfer of the detector response between arms. The finite shift comparison does not require knowing the photon frequency in units of MeV.

For a detector bounded between zero and one, replacing normalized weights \(u_i\) by \(v_i\) can increase a fraction by at most \(\sum_i (u_i-v_i)_+\), the total variation distance. Allow also for measured detector drift, contamination and counting uncertainty. Only a contrast that survives the worst admitted combination fixes the shift order. For an angular acceptance window test the extremal angles, or match the conditional distribution of angles in the proved comparison. [Uncertainty lemmas](Comparator.lean)

On the bounded Level 202 apparatus two funded arrivals in separate exposures gave 0 and 2 tasks out of two at successive settings. The same total number of arrivals pooled as dark plus double gave 1 and 1. These receipts exclude a common ordered shift on those two ensembles. They identify an experimental control for a physical recoil test. They do not yet supply an elastically scattered photon, a calibrated deflection or a baryon mass. [Native books and controls](../../experiments/particle_identification/photon/angular_aperture/work/pulse_mixture/README.md)

A further independent comparison uses the photon released in capture and the threshold for the reverse deuteron reaction. Their energies give the binding and mass sum on the stated kinematic domain. The capture energy and an independently known mass sum also forecast the breakup threshold. [Reciprocal capture and breakup](BINDING.md)

A separate comparison weighs two resting targets by timing their free recoil after pulse reversal. Three recoil readings can test the pulse’s invariant mass without assuming it vanishes. A paid test separates independent echo sources that give the same complete caller record. [Three-recoil inference](radar_mass/CASCADE.md) · [Two replies and their source](radar_mass/native/README.md)

The three face gateways admit a more specific test. On 2,144 earlier paid paths the largest sum of candidate local deflections reached only 136.931 times a single reference deflection. On a complete Level 4 sphere one paid release traversed each of four guides with 1,834–1,838 interior turns. The same receiver detected all four arrivals and the short reference, and its work readings tied throughout. The [calculated thresholds](GATEWAYS.md) and [actual observer records](port_tracks/README.md) specify which four energy-sensitive contrasts would resolve the row.
