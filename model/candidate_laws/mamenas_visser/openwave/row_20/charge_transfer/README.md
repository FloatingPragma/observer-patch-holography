# A mechanically calibrated source and a distant native clock

**The finite charge-to-field prediction closes when the source and its mechanical reference both participate in the retained comparison.** Both laboratories measured the signed work response of the source itself and then read the native clock and an independent moving test body on a held remote edge. The predicted drop is \(q/10\), including \(+1/15,-1/30,0,+1/10,-1/10\) for the five material preparations. A mechanically neutral source gave a clear positive distant signal when its reference stayed at the force balance. OW-20 remains Partial for the physical far-field electric law. [Sources, two-laboratory raw counts and interval forecasts](results.json) · [Frozen comparison](DESIGN.md)

| Measured source and reference | Fixed remote drop | Remote native clock, both labs | Remote mechanical work, both labs |
| --- | ---: | --- | --- |
| Marked constituent against 001 | \(+1/15\) | [0.06457, 0.06871] | [0.06621, 0.06713] |
| Clear constituent against 001 | \(−1/30\) | [−0.03543, −0.03125] | [−0.03367, −0.03301] |
| Three slots 100 against 001 | 0 | [−0.00617, 0.00616] | [−0.00056, 0.00058] |
| Three slots 011 against 001 | \(+1/10\) | [0.09378, 0.10630] | [0.09902, 0.10098] |
| Complemented stock, host and background | \(−1/10\) | [−0.10645, −0.09340] | [−0.10099, −0.09901] |

The ordinary delivered-register control left every remote mechanical interval for these five sources within ±0.00057. A doubly repeated source/reference, and a source switch that interrupts emission despite a measured \(+1\) charge, each gave a remote interval containing zero. With the remote test body's contact cut the native clock still read [0.09388, 0.10629] on the positive source and the mechanical instrument had exactly zero work. The preceding figures are simulated counting intervals, rounded outward. [Complete return and cut controls](results.json)

## Which preparations actually share the measurement?

The gateway archive gives two ordered triples, 100 and 011, each with its original three material rays. We reverse the one-mark reference word to 001. We re-prepare these same rays and sectors at cell addresses 0 and 3 across three temporal slots. This tests their point-source combination. The original spatially separated triple has its own form factor. A repeated one-constituent source averages its three slots, while a three-constituent source sums them. The source's 41-position Fourier rotor receives one phase per mark difference. We apply this operator to the archived vectors, read the rotor's momentum sign on field reversal, and read its kinetic energy with the original 512-position clock. Its positive unit is one marked stock against an empty host. Independent isotropic native SWAP banks read the initial sectors. The supplied force contact measures \(+2/3\) and \(−1/3\) on the individual constituents and zero and one on the two composites. [Actual gateway stocks and force calibration](../../observer_metrology/charge/README.md) · [Source controller and independent Fourier check](__main__.py)

In the direct release, one stock sits at 0 and its reference sits at 3. The reverse release interchanges the two at the same addresses. All other input stocks, clocks, service opportunities and detector settings are matched. On each uniformly selected edge, observers retain the two sharp SWAP comparison outputs, commit their sectors and use the corresponding fresh stocks for the next visit. Sector means average on each edge even when two marked stocks are present. For fixed clock age distribution, write \(G_v(s)\) for the response at \(v\) to one marker at \(s\). The source–reverse difference of the local reading is
\[
  q\,[G_v(0)-G_v(3)] .
\]
The common background and the constant field offset cancel. OPH gives the antipodal Green values \(1/4,1/20,-1/20,-1/4\) at native ports \(0,1,8,3\). Thus the held drop from 1 to 8 is \(q/10\). The source read and receiver comparison use independent stocks with the same preparation. The raw detector distributions come from forward propagation over all 512 marker ages. [Finite charge, offset and link identities](ChargeTransfer.lean) · [Independently measured Green potentials](../comparison_green/README.md)

The remote station blindly reads its local committed sector with the original first-sector native Ramsey probe and the local force contact. Each trial in the joint bank records a rotor momentum and a Ramsey result. Fresh work cohorts prepare incoming momenta \(+2,-2\) and reverse the field. The combination of the four mean energies, divided by 16, reads the signed impulse in rotor bins. Subtracting the reverse release and applying the independently measured positive-unit calibration then gives the remote mechanical response. This uses the supplied sector-controlled contact at the detector. It does not establish a freely accelerating probe or the electromagnetic value of \(\alpha\). [Finite kinetic-work identity](../../observer_metrology/charge/ImpulseWork.lean) · [Independent multiple-marker and detector tests](test_transfer.py)

## A source-force reading alone leaves the remote signal undetermined

Leave the one-mark reference on the source balance but disconnect it from the emitter. The neutral 100 source still measures zero there. With its three input slots distributed between the two point addresses as before, the remote mechanical link reads **[0.09904, 0.10097]**. Changing only the balance's reference to an empty word gives a measured \(+1\) source and the same remote signal within uncertainty. On the matched neutral release its reading was within ±0.00058. The observer can distinguish whether the reference actually enters the emission process. A physically supplied rotor force and a local charge measurement therefore determine the distant response only once that source-to-current premise is specified on the same construction. [Matched and disconnected raw counts](results.json)

## Which exterior can carry this calibrated current?

The original charge-radius study measures a rotating finite face and its angular form factor. The gravity radar reconstructs a convex interior from its 30 surface edges but measures a direction-even mark rate. Exchanging the two endpoints of a sharp marker reverses the current and leaves that radar timing unchanged. Neither experiment supplies a set of nested radial currents on this charged preparation. [Finite-face charge geometry](../../observer_metrology/charge_radius/README.md) · [Volume and signed-current crosswalk](../comparison_green/README.md#does-the-measured-three-dimensional-gravity-volume-supply-the-exterior)

There is a quantitative implication on the actual larger federations. Randomizing the return address uniformly yields the source difference \(q(\delta_0-\mathbf1/N)\), taking identical releases on the coincident address. The same finite averaging identity on every edge shows that all earlier held clock residuals scale by \(q\). With the independent unit source's measured work interval included, the residuals against \(B+A/r\) are **[−0.03084, −0.02346]** on 20 cells, **[−0.03025, −0.01468]** on 80, and **[−0.04944, −0.01976]** on 320. This is an inference from existing large-board observations, with at least 98% combined counting coverage. Calibrating the source charge leaves the already measured far-field discrepancy in place. [Per-charge transfer and original receipt hash](results.json) · [Original independent large-board reads](../comparison_green/results.json)

The two laboratories used \(2^{38}\) simulated starts per remote setting and the original \(2^{21}\) per charge-balance setting. A remote linear-mean bound uses an allowance of 65,536 tests. The original work meter uses 32,768. Fewer than 6,500 primitive comparisons across this packet imply joint coverage above 99% by a union bound. The earlier large-board observations retain their independent calibration and stated coverage. Run from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_20.charge_transfer --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_20/charge_transfer
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_20/charge_transfer/ChargeTransfer.lean)
~~~

