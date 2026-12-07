# Does the stationary pair change its energy gap when its length changes?

The observers obtained the energy gap and a round-trip reading on the **same pair at the same contact settings**. Changing one surrounding material contact detunes the pair. Changing two symmetrically preserves its even–odd gap and changes the energy of the matched guard relative to the pair. Each intact electric ranging instrument gives a return at the same two sender-clock landmarks across all four material settings. **These preparations supply no resolved change in the pair’s proper length. A physical strain coefficient is still undetermined.** [Joint comparison and release hashes](comparison.json)

## What the observers read

On the complete Level 2 sphere the pair is 82 and 94. On both Level 202 cuts it is 1597173372 and 1597173375, with the second observer at the original vacancy reservoir. At each end, select one neighbouring load contact with a neutral upper single. Change the strength of those contacts on fresh matched replicas. The exchange on the dimer is live throughout. Local energy spectroscopy uses an independent two-frequency cell clock. Timing uses two directed electric signals and local field-clock readouts. The two acquisitions have common named endpoints and specified settings. Their local units still need a correspondence to one physical metric. [Spectroscopy and simulated count banks](spectroscopy.md) · [Timing records and clock readout](ranging.json)

| Neighbouring material contacts withdrawn | Dimer frequency in its calibrated clock unit | Endpoint imbalance in the same unit | Immediate round trip in sender landmarks, either direction |
| --- | ---: | ---: | ---: |
| Neither | 1 | 0 | 2 |
| Left only | $\sqrt{65}$ | −8 | 2 |
| Right only | $\sqrt{65}$ | +8 | 2 |
| One at each end | 1 | 0 | 2 |

The central values in the table come from the complete generator on the enrolled records. They were also tested by reconstructing the frequency and the signed imbalance from simulated readings. At Level 202 on the radius-7904 cut, the simultaneous 99% intervals give **0.977–1.024** for the intact frequency and **0.976–1.023** after the symmetric change, rounded to three decimals. The joint bound on their difference is **[−0.04794, +0.04581]**, rounded outward. The two unilateral frequencies are near 8.06. The independent phase readouts recover an exchange strength compatible with 1 throughout. Thus the changed oscillation frequency identifies unequal endpoint energies. [Raw records, comparison of both cuts and assumptions behind the count intervals](spectroscopy.json)

With the material and electric controls kept separate, the ratio of the two measured immediate round trips is **1**. Asking the far station to hold the reply for one extra landmark gives **3** on the sender’s hand; accounting for the registered wait recovers **2** on this calibrated instrument. Electrically withdrawing the spectator contacts as well prevents this same protocol from completing a two-ended private signal comparison. A missing return supplies no value of length. These are commissioned finite field windings. The experiment does not assume a freely propagating pointlike photon. A separate material route connects the same endpoints around five edges. A direct swap with extra waiting can match the detour’s clock reading. [Electric replay](ranging.py) · [Independent material-route controls and distance hypotheses](ruler.md)

## What must enter a gravitational stress inference?

For the **original guard versus blank** comparison call the odd-minus-even energy gap $J$ and the guard-minus-even energy $B$. The signed material work, with both parity outcomes retained, is

$$W = B-J/2.$$

We measured the terms of this identity separately at the same symmetric contact settings. Each selected blank orientation puts eight units of load energy on the two neighbouring contacts; the matched guard puts zero there. The live dimer exchange is unchanged. For all 64 fine readings per panel, both parity levels and the guard level remain stationary under these symmetric settings.

| Remaining spectator load strength | $J$ | $B$ | $W$ |
| ---: | ---: | ---: | ---: |
| Full | 1 | 0 | −½ |
| Half | 1 | 4 | +3½ |
| Zero | 1 | 8 | +7½ |

For a common homogeneous proper strain $s=\log(L/L_0)$ the material energy plus integrated stress trace, under the stationary virtual-work hypothesis, would be $(B-B')-(J-J')/2$, with derivatives taken with respect to $s$. In particular, the shorter formula that uses only $J'$ requires an independently controlled guard-to-even offset response. Selecting even versus odd on the **same** blank eliminates that common offset and changes the tested preparation. Work stores, supports and traction at the enclosing surface still contribute to the full active source. [Whole-source energy measurement](source-work.json) · [Full-generator replay](source_work.py) · [Lean identity](SourceStrain.lean)

A decisive run needs two independently distinguished lengths of the same pair, the source levels measured at both, and control of the physical clock rate and signal turnarounds. A secant uses the observed difference in log length. Inferring the tangent for the stress law also requires a local response law or a bound on curvature. Smooth positive functions can agree on a finite set of gap data and have different slopes at the comparison point. [Finite error bound and identifiability proof](StrainRuler.lean)

From the repository root, run the acquisition modules listed in the component reports, then check the saved comparisons together.

~~~sh
python -m model.candidate_laws.reciprocal_seam.openwave.row_26.mass_gravity.stress.strain.source_work
python -m model.candidate_laws.reciprocal_seam.openwave.row_26.mass_gravity.stress.strain.comparison
~~~

## Can these observers add shared facts at fixed radar range?

Four alternating, independently chosen marks give 16 possible shared transcripts. Immediate returns take two local phase increments throughout, with earlier field signals retained. The production journal separately establishes 317 common origin reports at closure on Level 2. The original Level 202 deposition contains observer 0’s journal and local material records for reconstructing the two endpoints. A test of cosmological expansion uses freely tracked observers. [Continuous two-way mark and reply](shared_range.md) · [Original journals](journal_growth.md) · [Level 202 comoving echo and spatial-volume test](../../../../row_28/comoving_echo/volume_bridge/README.md)
