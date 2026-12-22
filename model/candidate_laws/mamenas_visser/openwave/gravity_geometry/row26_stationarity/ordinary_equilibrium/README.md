# Fixed-volume entropy balance with twelve sector readers

Twelve native readers and thirty seam clocks give a finite example in which **one positive area price predicts the first-order entropy response to every change in the joint distribution of the recorded sector tags**. Changing the source stock changes that price. The ordinary isotropic source has a saddle at this balance. A separate polarized preparation has a strict local maximum. [Polarized equilibrium and its certificate](../conditioned_equilibrium/README.md) · [Original asymmetric cell and equal-area controls](../equal_area_control/README.md)

Six disjoint seams join ports in the same coordinate plane of the law. An independently booked source comparison controls whether each pair receives two equal tags or two independent fair tags. This prepares a correlation of \(8/27\). Reading both tags after native service measures that correlation. Independently, two neighboring ports count the elapsed half-rate reference ticks to the first active three-sign comparison. Matching and differing tags cost respectively \(27/16\) and \(9/8\) ticks on average. Thus each of the thirty measured lengths is \(\ell_e=(45+9m_e)/32\), where \(m_e\) is the pair-sign mean. Twenty triangles determine the boundary area. Their closed convex filling determines the volume on the branch tested here. [Source and instrument registration](DESIGN.md) · [Native acquisition](acquire.py)

At the ordinary reference the measured coefficient is **[30.70968, 30.71765] nats/tick²** at simultaneous 99% coverage. The exact value is **30.7136680643**. Increasing the six-pair correlation along a symmetric fixed-volume path gives \(dS=-1.83272725\) nats and \(dA=+0.05967139\) tick² per unit change. A held nonsymmetric split, a one-seam intervention and a twelve-tag parity change all use the same ordinary price. The word and clock readings of the modular energy agree on all 20 signed held pairs across the three correlated reference preparations. Interchanging the accepted comparator signs reverses the geometric prediction; the largest registered contrast then misses by 0.08591 nats. [47 independent register and clock panels](records.json.gz) · [Readings and simultaneous uncertainties](results.json) · [Thirty-clock reconstructions](geometry.json)

At the ordinary reference \(S+\eta A\) has **positive** second derivative \(+0.8534585254\) on one path at exactly fixed volume. At strain \(+1/64\) the measured increase is **0.00010650 nats [0.00008822, 0.00012479]**. Changing twelve-tag parity at the same strain lowers it by **0.00021193 nats [−0.00022995, −0.00019390]**. The ordinary material establishes the first-order balance and supplies a control for a saturated ceiling. Its two other source settings give area prices 30.43630 and 37.12976. [Finite proof and counting bounds](PROOF.md) · [Exact rational certificate](certificate.py)

Run these commands here. The first replays inference with the Python standard library. The next two regenerate the sufficient statistics from the native law and reconstruct all 30 edges. The last checks the six finite implications and the published stationarity theorem in Lean.

~~~sh
python3 -B check.py
OPENBLAS_NUM_THREADS=1 ../../../../../../../.venv/bin/python -B acquire.py
OPENBLAS_NUM_THREADS=1 ../../../../../../../.venv/bin/python -B geometry_check.py
(cd ../../../../../../../Lean && lake env lean -DwarningAsError=true -j1 ../model/candidate_laws/mamenas_visser/openwave/gravity_geometry/row26_stationarity/ordinary_equilibrium/OrdinaryEquilibrium.lean)
~~~

