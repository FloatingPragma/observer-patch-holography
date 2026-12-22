# Which spatial spin and magnetic response can two observers distinguish?

Both observers resolved the defining two-dimensional rotation pattern on the **supplied spinor carried by charged tag 1**. The returned material acted as an ordinary vector. A spin-3/2 control also changed sign under a full turn. A 72° rotation separated it from the spinor. A more stringent comparison reproduced the spinor readings on all 120 lifted cell rotations and differed on one additional 36° spatial turn. These observations specify which angular action the experiment can identify. [Frozen protocol](PROTOCOL.md) · [Raw positive, negative and refused counts](results.json)

Each station uses the terminal tag selected by the earlier daughter comparisons on the fixed level-13, mesh-64 preparation. The original negative charge link, real material triplet and two public clocks are enrolled on the same source. After 64 accepted services the two path arms carry identical matched-return losses. The source is heralded before the angular intervention. A spatial rotation can change the addressed port. A separate address-only inverse permutation co-locates the arms without undoing their relative polarization turn. This coherent routing and the auxiliary spin actions are supplied. The scalar phase along an isolated branch would be invisible without the registered reference path. [Daughter selection](../electron_roles/README.md) · [Register and spatial-rotation conventions](../../../../../experiments/mamenas_visser_family_measurements/electron_prediction/identity/README.md)

| Preparation | Full turn, A / B | Mean 72° fringe, A / B | Independent 36° fringe, A / B |
| --- | --- | --- | --- |
| Supplied spin ½ | −1 / −1 | +0.80912 / +0.80916 | +0.95088 / +0.95097 |
| Supplied spin 3/2 | −1 / −1 | +0.24989 / +0.24988 | +0.76963 / +0.76926 |
| Two-dimensional component of supplied spin 11/2 | −1 / −1 | +0.80904 / +0.80901 | −0.11476 / −0.11365 |
| Returned material in its canonical spatial frame | +1 / +1 | +0.53896 / +0.53938 | +0.83546 / +0.83504 |

Entries are bright-minus-dark per heralded return. The simultaneous 99% half-width on each listed fringe is at most 0.00255. The printed receipt includes every refusal. The first 120 settings use both paths to each of the cell's 60 proper spatial rotations. The 36° spatial rotator is independently supplied. Its angle has a different operational meaning from the parameter π/5 multiplying the native seam generator. [Detector implementation](angular.py) · [Both station readings](results.json)

## What the finite rotation records prove

Let $G$ be the binary icosahedral group of order 120, $U(g)$ the coherent spatial action on a prepared source, and $\chi(g)$ the real character of the defining spin doublet. A station reads the real part $v(g)$ of its rotated-path overlap. The weight of the source in copies of that doublet is
$$
w_2=\frac{2}{120}\sum_{g\in G}\chi(g) v(g).
$$
The weighted operator commutes with the group. On each irreducible component its trace is fixed by character orthogonality, giving the identity on copies of the defining doublet and zero on the others. This also covers a polarized source. Interval propagation uses the sum of absolute coefficient weights and the simultaneous bound on the measured fringes. The two stations' lower bounds on the supplied spinor weight are 0.99592 and 0.99584. Their upper bounds on the returned material's doublet weight are 0.00400 and 0.00411. On the stipulated rotational actions the ideal weights are exactly one and zero respectively. Estimators and intervals in the receipt are shown before clipping to the physical range.

A finite rotation pattern does not uniquely extend to continuous spins. For a physical spin $n/2$, its character as a polynomial of the spinor trace satisfies $P_0=1$, $P_1=x$, $P_{n+2}=x P_{n+1}-P_n$. Summation over the five rotation classes gives one copy of the defining binary doublet in spin ½, zero in spin 3/2 and one in spin 11/2. Preparing just the two-dimensional component in the last case reproduces every rotation fringe of the unpolarized spinor on this finite group. On a spatial turn midway to the port's 72° rotation the two receivers separate the sources by over one unit of signed fringe. This excludes that specific alternative on the added rotator. Identifying the spin of a freely moving excitation requires a physical spatial action or a theorem connecting a measured finite action to it on the same source. [Exact class sums](SpinCharacters.lean) · [Intervention and overlap regression](test_spin.py) · [OPH particle construction](../../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex)

## What remains to measure about electromagnetism

On fresh transverse spinor copies the path sensor reads the phase of the charged loop and an independent internal spin sensor reads precession. Write the laboratory intervention as $e^{iq\phi}e^{-i\eta b\sigma_z/2}$. On the earlier runs the local field dial was zero. Every $\eta$ then gives **the same operator on every input**, even while loop reversal measures $q$. The earlier charge, weak-family and spatial signs therefore leave the magnetic coupling open.

| Local dial | Loop charge, A / B | Spin response per dial unit, A / B |
| --- | --- | --- |
| Disconnected | −1.00016 / −0.99994 | −0.00043 / +0.00024 |
| Supplied spin response | −0.99981 / −1.00013 | +1.00106 / +0.99959 |

The loop charge covers −1 in both arms in both labs. Reversing the separate local dial resolves the two spin responses, with simultaneous 99% intervals in the receipt. The added response is a detector calibration. A physical electron magnetic test compares the spin-precession and cyclotron frequencies of the **same moving charge in the same calibrated magnetic field**. The physical magnitude ratio $|g_e|/2$ is about 1.00115965218. An Aharonov–Bohm loop alone supplies no local-field or cyclotron-frequency measurement. [Experimental magnetic moment](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.130.071801) · [OPH discussion of source circulation and exterior field](../../../../../../paper/executable_observer_construction.tex)

Other useful records are signed deflection under field reversal, exchange of two independently prepared **whole tagged excitations**, and conversion of this tag into a neutral partner independently identified through electron-flavour weak detection. A charge-conjugate supply with equal recoil mass allows a further energy-balance check using calibrated outgoing radiation. The charged-family interaction here already determines the terminal role. It supplies no independently identified electron neutrino, positron or photon. [Native exchange and charge proof](../electron_identity/README.md) · [Weak-family detector](../../../../../experiments/mamenas_visser_family_measurements/family_hypotheses/charged_leptons/README.md)

Replay from RER with `OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.observer_metrology.electron_spin --check`. From `Lean/`, check the finite class sums with `lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/observer_metrology/electron_spin/SpinCharacters.lean`.
