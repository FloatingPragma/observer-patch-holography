# Distinguishing true zero charge from three units of charge

An electromagnetic flux angle of \(2\pi/3\) can measure the fractions in three charge classes without deciding whether a neutral-looking traveller carries 0, +3 or −3 charge units. One independent **upper bound on the mean squared electric charge of those same travellers** can settle or bound that ambiguity. No bound on the charge of an individual traveller is needed. The earlier [one-traveller flux measurement](README.md) specifies the coherent preparation, phase reference, electromagnetic coupling, visibility calibration and controls. A positive paid count or native ternary residue does not supply that electromagnetic measurement.

### A finite population bound

Measure the calibrated complex fringe at the \(M\) roots of unity for an odd \(M=2B+1\), or its independent quadratures. Assume quantized charges \(q\) in a unit \(e_*\) established independently on this sample. Grouping the standard finite character sum by residue returns exactly \(w_r=\Pr(q\equiv r\pmod M)\), for \(-B\le r\le B\), even with arbitrarily large charges. The cheapest assignment in squared charge has mean \(S_0=\sum_r r^2 w_r\). Put \(p_r=\Pr(q=r)\). For any different charge in that residue, the smallest possible absolute value is \(M-|r|\). Therefore
\[
  \sum_r (M^2-2M|r|)(w_r-p_r)\;\le\;\mathbb E[q^2]-S_0.
\]
This is a joint budget for all mistaken charge assignments. Each weight is strictly positive. If the independently measured upper bound \(S\) equals \(S_0\), **every populated traveller has exactly its centered charge**. A finite excess permits \(w_r-p_r\le(S-S_0)/(M^2-2M|r|)\), capped at \(w_r\). The joint budget is sharp given just the residue weights and an upper moment bound. For any admissible set of misassigned weights, keep the rest at the centered charges and put each misassigned fraction in its nearest other representative. An upper bound below \(S_0\) contradicts the common-population, calibration or integer-charge assumptions at the stated coverage.

For \(M=3\), let the residue fits be \((w_{-1},w_0,w_{+1})=(1/4,1/2,1/4)\). If an independent measurement gave \(S\le3/5\), the total population outside \(-1,0,+1\) would be at most 1/30. At most 1/90 of the entire sample could be falsely classed as neutral. If \(S\le1/2\), both the true neutral and true negative-unit populations are identified exactly. These are example readings. With simultaneous interval estimates use an upper bound for \(S\), a lower bound for \(S_0\), and the uncertainties on \(w_r\) when quoting \(p_r\). A bin assignment alone provides no value of \(S\). [Exact arithmetic and sharpness controls](moment.py)

The two unresolved populations in the [two-input control](README.md) show where this test runs out of sensitivity. For the zero-residue source, both have a mean squared charge of 36 and unit weight in the zero bin at M=3. The true neutral fractions are still zero and 5/9. In contrast, unit weight in that bin and an independent upper moment of 0.09 would imply at least 99% true neutrals. Putting 1% at charge +3 attains the bound.

A verified second moment also controls flux-angle error without a hard charge cutoff. If every applied angle in a setting differs by at most δ from its calibrated value, the error of the mean complex fringe from that cause is at most δ√S. The individual phase error in the complex plane is bounded by |q|δ, and the mean of |q| cannot exceed the root mean square. Include that error before estimating the residue fractions.

The [finite Lean proof](Moment.lean) verifies the integer gap, a representative attaining it in every residue, the weighted budget and the conclusion for every positive-weight traveller at the minimum.

### What an observer could measure for the second bound

On a closed surface enclosing just the tagged excitation, suppose calibrated outward electric displacement fluxes \(D_i\) obey \(\sum_i D_i=q e_*\). An independently justified positive field-energy budget \(H\) on disjoint detector regions might give \(\sum_i D_i^2/(2c_i)\le H\), with positive calibrated coefficients \(c_i\). Weighted Cauchy–Schwarz then gives
\[
  (q e_*)^2\le 2\big(\sum_i c_i\big)H .
\]
For common coefficients, an independent upper bound on the mean of \(H\) gives \(S\le 2(\sum_i c_i)\,\overline H/e_*^2\). For differing coefficients average the product on each trial. Neither a particular spherical geometry nor a seconds-per-tick conversion enters the finite inequality. If the detector measures a difference field, bound the positive norm of that difference field; subtracting two total energies does not in general do so. Independently control other enclosed charges and background flux, field stored outside the measured cells, energy exchanged with the detector, and use the same selection weights in both instruments. This is one physical route to a second moment. The coefficient, Gauss-law attachment and energy budget are explicit premises.

On the [four-stop shortage](../vacancy_motion/signed/README.md) and the [two-counter probe](../buried_target/README.md) the observers can price a task and assay a residue. All three signs can give the same exit paths, and a co-moving one-contact sum can lose the original sign. Neither experiment measures displacement flux or the positive field-energy budget. These records cannot be substituted for the two independent readings above. Even successful identification of charges 0 and −1 would still require the electromagnetic radiation and charged-lepton spin and mass comparisons on the same preparations.
