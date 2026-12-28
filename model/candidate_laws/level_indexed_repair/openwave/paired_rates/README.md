# Can a pilot calibrate the receiver while the source is present?

**2a · Observer measurement.** At station 32676876, opening the science shutter adds one paid output. Admitting a pilot first changes **which neighbour** gets that extra payment. Pooling all three neighbours removes this effect and counts the admission exactly. This pooled reading is the same for the positive and neutral source preparations. An alternative experiment that exchanges two responses between detector arms could compare neutral-current rates without an absolute brightness standard. [Common-flight preparation and archived tickets](../../experiments/particle_identification/joint/weak_weights/late_choice/README.md)

### What the 96 native readouts decide

The detector enrolls the payment from G before its choice of zero, one or two local grants. Call its three actual payees A, B and G, respectively 32670739, 32676879 and 32676889. Hold or release the science payment and independently hold or release the pilot. Let \(N_{sp}\) be the vector of three delivered counts on a matched exposure, with the science and pilot shutters at \(s,p\). The interaction of the two admissions on these readings is \(N_{11}-N_{01}-N_{10}+N_{00}\).

| Grants chosen by the detector | Science gain with pilot off | Science gain with pilot on | Interaction on (A, B, G) |
|---:|---|---|---|
| 0 | A | B | (−1, +1, 0) |
| 1 | B | G | (0, −1, +1) |
| 2 | G | A | (+1, 0, −1) |

Consequently a common weighted output cancels pilot interference at every setting exactly when all three weights agree. Up to units this leaves the total number paid. The entire post-flight records, including admissions, local credits, grants, readout words and refusals, match between the two donors for each priority and marking setting. Thus even a nonlinear reader of that panel gives the same answer on the two donor signs. Earlier source books distinguish them. This is a test of the installed detector on enrolled preparations. [Recompute the contrasts from matched receipts](check.py) · [Finite invariant](Swapped.lean)

### A calibration that can fail independently

Suppose Ada and Bea operate arms A and B on two blocks of comparably prepared emissions. Enroll pulses before the choice, record misses, and use matched source-off exposures to subtract additive backgrounds at each setting. In block 1 route response \(u\) to A and \(v\) to B. Exchange the routes in block 2. The following entries are **expected or exact exposure-normalized yields**. They require a common incident mode mixture in both blocks and both arms. The brightnesses \(F,G\) may differ.

| Block | A | B |
|---|---:|---:|
| 1 | \(F a u\) | \(F b v\) |
| 2 | \(G c v\) | \(G d u\) |

The arm factors include splitting fractions, acceptance, kinematic corrections and efficiencies. Establish that they act multiplicatively on these responses. For positive denominators the measured cross-ratio is

\[
Q=\frac{A_1 B_2}{B_1 A_2}=\kappa (u/v)^2,\qquad \kappa=ad/(bc).
\]

Stable **relative** acceptance gives \(\kappa=1\) even when both arm gains drift together. Independently bounding \(0<l\le\kappa\le h\) gives \(Q/h\le(u/v)^2\le Q/l\). Propagate count, background and drift errors together, keeping denominators separated from zero. The expectation identity does not make a ratio of noisy counts unbiased. An equal-response reference assigned to both arms independently of the unknown science responses measures \(\kappa\) if the relative acceptance transfers to the occupied science exposures. Test source, reference, both and neither at each setting to detect a change upon insertion; establish spectral and routing equivalence separately. The native table gives a direct failure of additivity for every single-door reader.

Two exact controls delimit the inference. With brightness 4 in each block, true rates \((u,v)=(1,4)\) and efficiencies \((a,b,c,d)=(1,1/4,1/4,1)\) give four counts of 4. Equal unit rates and unit efficiencies give the same four counts. Even at constant efficiency, rates of (4,1) in block 1 and (1,4) in block 2 give \(Q=1\). A brightness reading alone cannot exclude that mode-mixture switch. [Exact controls and checked ratio bound](check.py) · [Proof](Swapped.lean)

**Connection to the photon comparison.** On one common incident ensemble, three switched comparisons could establish the two left/right equalities and the inequality between the two right rates. The existing neutral-current theorem then applies if the selected probes, chiral channels and squared-current response have been established. An overall common yield scale cancels in those comparisons. On the resulting photon line the right-rate ratio is the squared charge-magnitude ratio. Its switched measurement therefore gives \(|q_1/q_2|=(Q/\kappa)^{1/4}\). The physical sign still needs a sign-sensitive observable. The Level 202 panel establishes enrollment and the pilot interaction. Its three routed doors have no independent chiral or electric calibration. [Neutral-current theorem and hypotheses](../../experiments/particle_identification/joint/RATES.md)

Run `python3 -IBS check.py` here. From the repository’s `Lean/` directory run `lake env lean ../model/candidate_laws/level_indexed_repair/openwave/paired_rates/Swapped.lean`.
