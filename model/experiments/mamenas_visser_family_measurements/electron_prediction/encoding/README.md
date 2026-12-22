# Can charged-lepton quantum numbers select one native mass?

Two anonymous preparations from level-13 cell 0 passed the same signed charge, weak-partner and odd-exchange tests in an exterior matter encoding. Their recoil gaps differ. At port 4 the two independent laboratories inferred **0.36557 and 0.36482 radians per accepted tick**. At port 10 they inferred **0.56821 and 0.57180**. Both stocks had two active native bookings. Neither source selection, detector calibration nor reported unit uses a particle mass. [Terminal counts and independent rulers](results.json)

| Measured quantity | Port 4 | Port 10 |
| --- | --- | --- |
| Native material enrollment into one circular mode | 45.90–45.94% | 34.17–34.18% |
| Recoil interval, lab A / lab B | [0.35794, 0.37332] / [0.35721, 0.37255] | [0.55785, 0.57868] / [0.56140, 0.58230] |
| Charged-to-neutral conversion at winding +5, negative / positive charge | 18.7% / 81.2% | 24.6% / 75.4% |
| At winding −5, negative / positive charge | 81.3% / 18.7% | 75.4% / 24.6% |
| Charge with an independent +1 reference, both signs | Approximately −1 / +1 | Approximately −1 / +1 |

The selected source polarizations follow the exposed sphere's real sector-1 product and the recorded two-sweep native itinerary. Each itinerary supplies the two conjugate circular phases of its three-dimensional rotation. A prepared copy passes a circular-mode herald. The apparatus then supplies a coherent two-component velocity encoding, a 128-site translating ring and momentum-mode preparation and recombination. Each laboratory uses two accepted events from its own public clock history. A massless calibration pulse moves exactly two sites in that interval. An independent quadrature ruler resolves the training winding of eight. [Sphere preparation](../../nucleons/README.md) · [Direct real-space release and spectral checks](test_encoding.py)

## The test at a held momentum

If \(C=\operatorname{diag}(e^{-ig},e^{ig})\) is the measured service on circular modes, the moving two-tick operator is \(C e^{-2iqX} C\). Its positive quasienergy obeys \(\cos(2\omega)=\cos(2g)\cos(2q)\). Recombining the zero-momentum and winding-eight paths gives \(2[\omega(q)-g]\). Inverting that one reading determines the intervals for \(g\) in the table. All tested native gaps lie on the positive-curvature branch below \(\pi/4\). The separately recorded stationary circular-to-axis phase agrees. The blind recoil calculation has no access to the stationary phase or weak-conversion banks. [Acquisition and inversion](__main__.py)

On the same positive-energy mode the velocity-rail polarization is

\[
\langle X\rangle = \frac{\sin 2q}{\sqrt{\sin^2 2q+\sin^2(2g)\cos^2 2q}} .
\]

The counter channels use an isometry from these two velocity components into the charged slots of the five-mode exterior register. For negative charge the \(X=-1\) component couples to its neutral partner and the \(X=+1\) component is a weak singlet. For positive charge the coupled component is \(X=+1\). Thus the measured recoil predicts the weak-conversion probabilities \((1\mp\langle X\rangle)/2\) at the held windings −5, 0 and +5. The opposite pointer translation accompanies each charged-to-neutral transition. Both readers' measured intervals intersect the recoil prediction in all 24 held cases. This establishes an operational axial chirality/velocity correlation on this guide. Testing a fitted three-dimensional Lorentz spinor and its weak interaction would require additional directions. [Joint weak partner, compensating pointer and dispersion counts](results.json)

## Colour, electric charge, physical rotation and exchange

The negative-charge left slot occupies all three colours and the lower weak slot, the right slot just the three colours, and its neutral partner the three colours and upper weak slot. Their bit masks are 23, 7 and 15. Complementation gives masks 8, 24 and 16 for the positive-charge construction. The two charged slots have identical \(Q=T_3+Y\) and both are colour singlets. The one-parameter phase pointer couples to this prescribed charge operator with a +1 standard and a separate neutral-partner reading. Counts establish the signs in this calibrated apparatus. An independent electromagnetic source would be needed to equate this coupling with the physical electromagnetic current. [Exterior matter certificate](../../../../../code/defect_particle_classes/results.json) · [Fermion-sector theorem and chirality hypotheses](../../../../../Lean/Screen/FermionSectorAssembly.lean)

Two separated, identical preparations enter an exchange interferometer after the native coin and guide flight. A one-particle rail crossing fixes the individual transfer phase. On the odd exterior Fock lift, the two-object return is the determinant of the measured-mode overlap matrix. Its dark detector clicked in every trial. An even-exchange control replaces that determinant by the permanent and gave zero dark clicks with the same one-particle routing. The grading applies to entire one-particle modes. The left and right internal masks have opposite exterior-degree parity, so using the parity of an individual internal mask as the statistics label would give incompatible assignments for one charged excitation. [Exterior register and statistics](../../../../../code/defect_particle_classes/PROOF.md) · [Interferometer](./__main__.py)

Five physical one-fifth turns gave zero dark clicks for the whole native vector. A supplied half-angle spinor representation on the encoded rails gave a dark click every time. A tensor product or exterior power of whole native vector ports also has central \(2\pi\) action \(+I\), including on every invariant subspace of that whole action. A projective boundary representation with an unobserved partner is a different construction. The odd exchange and spinor rotation observables therefore have distinct instrument ancestry. [Finite native angular records](../../assignments/angular/README.md)

Each elementary detector bank has \(2^{20}\) independent simulated trials. Two-sided Hoeffding bounds on the signed means, with a joint comparison allowance of 1,024, give at least 99% coverage for the displayed conditional intervals. The two fitted gaps demonstrate that a negative charged, colourless, odd-exchange particle with a neutral chiral partner can have more than one dispersion in the same RER encoding. These quantum numbers are shared by charged-lepton generations. A calibrated flavour-specific decay or weak-production history and an independent physical energy unit would be needed to select an electron and predict its mass. [Counts](results.json)

Reproduce the measurements from the RER root.

~~~sh
.venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.electron_prediction.encoding --check
.venv/bin/python -B -m pytest -q model/experiments/mamenas_visser_family_measurements/electron_prediction/encoding
~~~
