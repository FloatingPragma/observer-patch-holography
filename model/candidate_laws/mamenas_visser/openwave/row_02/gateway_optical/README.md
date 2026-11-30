# Optical recoil and the free guide clock on intact gateway releases

Both simulated stations resolved a reciprocal momentum transfer and a matching signed free energy change on the measured circular branches of two archived gateway releases. The upper branch takes energy from redshifted light. The lower branch supplies energy to blueshifted light. The optical recoil intervals agree with independently read standing frequencies on each preparation. Parking translation makes the energy change consistent with zero. Cutting the optical contact eliminates every reflection. [Frozen design](DESIGN.md) · [Detector counts](records.json.gz) · [Independent decoder](verify.py)

The preparations are the lowest eligible cell and port at each sphere level, selected before spectroscopy from the My Passport gateway archive. They are **level 12, cell 4194413, port 0** and **level 13, cell 16777454, port 9**. The supplied loader coherently packs both exit placements into two transverse rail labels at zero longitudinal winding. Its inverse recovers both placements and the original mark and clear orbital entries. All three rungs enter intact. Both launch phases and all 46 histories at each level are retained, including misses and stays. The axial channel accounts for over 11% of enrolled counts in the winning moving banks. Each destructive read uses a fresh preparation. [Source packing and its inverse](source.py) · [Gateway archive](../charged_gateway_phase/README.md) · [Prior release](../gateway_recoil/README.md)

| Terminal band | Signed optical loss, chart energy units | Independent moving line minus standing line |
| --- | ---: | ---: |
| Upper circular doublet | [0.03582, 0.03654] | [0.03574, 0.03664] |
| Lower circular doublet | [−0.13811, −0.13736] | [−0.13816, −0.13730] |

The clock intervals enclose the simultaneous comparisons across donors, launch phases, both illuminations and both stations. The inference adds the finite pulse allowance to the measured optical interval. Each selected circular reflection has a simultaneous 99% lower probability above **0.38750 per gateway enrolment**. The receiver decodes signed incoming and outgoing photon windings and an independent material winding from their own translation counts. On every moving winner it finds $p_{\rm mat}-p_{\rm initial}=k_i-k_f$, including when incidence is reversed. Light frequencies come from separate vacuum-referenced clock counts. The moving clock holds the reflected material with optical coupling off and reads its terminal free line. The standing clock uses another copy of the same archived release and the same band reader. The chart rods and ticks give light speed one in both directions. [Acquisition](measure.py) · [Signed clock and wavelength readouts](../../observer_metrology/mass/optics.py)

## Finite implication on the measured guide

For a circular rung with magnitude $\alpha$, the supplied two-rail guide has $\cos(2E/64)=\cos(2\alpha/64)\cos(2p/64)$. The guide retimes the measured exit-seam rotation on the symmetric rail combination and its inverse on the antisymmetric combination. The grating implements the same momentum shift on every internal component. The finite free-detuning bound applies separately to each incoming energy component. The independent decoder bounds the possible amplitude reaching the selected detector from the opposite input band before using the bright probability to limit detuning. The largest allowance for moving comparisons is below **0.000155 chart energy units**. [Guide and exact trace check](guide.py) · [Finite detuning theorem](../../observer_metrology/mass/OpticalRecoil.lean) · [Finite recoil identity](../../../../../experiments/mamenas_visser_family_measurements/rest_mass/RestReadout.lean)

The finite identity inverts measured $|p|$ and $|\Delta E|$ to the rest-line magnitude on the selected guide band. Intersecting the optical recoil intervals alone gives **[0.33483, 0.33772]** for level 12 and **[0.33477, 0.33781]** for level 13, in chart rest-energy units. Intersecting with the independent standing clocks gives **[0.33614, 0.33646]** and **[0.33613, 0.33647]**, respectively. These intervals use no target mass or physical unit conversion. The parked run retains the grating's winding ledger and gives zero-compatible material and optical energy gaps. The cut removes the optical exchange entirely.

These measurements discharge the finite recoil premises on the measured branches of the supplied chart. The full release also occupies its axial channel. To use the common Lorentz-shell implication for native charged matter, the next comparison must identify the same free band and measure reciprocal translational momentum and its energy change under independently ranged native propagation. **OW-02 remains Partial.** [Native mass-shell premise](../charged_recoil/ChargedRecoil.lean) · [Native onward control](../gateway_recoil/README.md)

Replay from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.gateway_optical.measure
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.gateway_optical.verify
~~~
