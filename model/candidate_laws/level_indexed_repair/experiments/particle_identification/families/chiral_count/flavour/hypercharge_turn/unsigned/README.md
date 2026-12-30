# What can an unsigned hypercharge detector identify?

**Two inclusive counts and a weak-current slope can force three colourless weak doublets, each with |Y| = ½.** Even perfect unsigned measurements on individual fields leave a choice between three ordinary families and a mixture containing a mirror family. One additional two-arm comparison could resolve that choice without assigning a sign to either particle.

These are finite predictions for a detector. They use the [same group, anomaly cancellation and active-field budgets](../README.md) at one unbroken four-dimensional scale: `Iw,Ic < 13/2` and `S = Tr Y² < 12`. The independently normalized running measurements must account for thresholds and scalar contributions. Absolute matter-component yields, a coherent primitive hypercharge command and the pair-source calibration below remain to be established on the reference law. [Running protocol](../../../RUNNING.md) · [Existing paid product operations](../../product_command/README.md)

### What the single-field measurements can force

For the primitive command U = exp(2πiY), fold each sixth-root phase k together with −k. Ask for **18 active Weyl-component equivalents in the ±1 bin and 18 in the ±2 bin**, with uncertainties excluding other integer counts. Each component has equal absolute weight, counting an unresolved field–antifield pair once on the common Weyl normalization. Fractions alone leave the overall multiplicity free.

The 36 components exhaust the colour-index budget: the fundamental and its conjugate each give six counted components per unit of colour index. A sextet gives fewer, an octet gives zero in either bin, and the total permitted index is at most six. Thus the counted coloured fields are all fundamentals or conjugates. The ±1 bin requires even weak dimension; the weak budget excludes a coloured dimension of four. Its 18 components give three coloured weak doublets. The remaining weak index is at most 3/2, leaving the six coloured fields in the ±2 bin as weak singlets. Colourless weak nonsinglets can only be doublets.

| Independently measured weak index | Allowed values of S | Number of charged rosters at each S | Colourless weak doublets in each roster |
| --- | --- | --- | --- |
| 5 | 5, 7, 9, 11 | 2, 4, 6, 6 | One, of hypercharge magnitude ½ |
| 6 | 6, 8, 10 | 2, 4, 8 | Three, each of hypercharge magnitude ½ |

The table counts conjugate orientations separately and suppresses arbitrary gauge-neutral singlets. It follows by enumerating all hypercharges allowed by the quotient and the strict square budget, retaining the colour-cubic, mixed-colour, mixed-weak, mixed-gravitational and cubic-hypercharge anomaly equations. The weak doublet parity is even in every retained roster. All are in the [exact enumeration](count.py).

A lower weak-index bound above 5 therefore forces the three lepton-magnitude doublets on this domain. An independent `9 < S < 11` gives the same result and selects the eight rosters at S = 10 even without the lower weak-index bound. Among those eight, three unit-hypercharge colourless singlets select four rosters: three ordinary families, two ordinary and one conjugate, and their overall conjugates. Each family cancels its own anomalies. Interchanging one complete family with its mirror leaves *every* additive one-field measurement which is invariant under conjugation unchanged, even when it resolves the full irrep up to conjugation. These tests alone cannot measure a chiral family count.

### One unsigned bit about two fields

Enroll only the ±1 bin. It contains three equal-sized coloured weak doublets. Let n of the three have sixth-root index k = 1 in the left Weyl convention. Independently draw a component on each arm with equal weights across the bin. The arms may contain matter, antimatter or a mixture with correlated helicities. Require the law of the two conjugation choices to be independent of *both sampled component identities*. It may be unknown. Write ρ for the probability of equal choices minus the probability of opposite choices, so −1 ≤ ρ ≤ 1. Neither arm needs a handedness or phase-sign outcome.

Compare a common U on the first arm and its inverse on the second, relative to doing nothing on either arm. The joint phase is one exactly when the two actual phase indices agree. Its probability is

`p = [1 + ρ ((2n−3)/3)²] / 2.`

Indeed the two independently drawn Weyl signs have product mean `((2n−3)/3)²`; the relative conjugation multiplies this by ρ. Every mixed roster has n = 1 or 2 and hence **4/9 ≤ p ≤ 5/9**. These endpoints are attained. A reading outside this interval, including uncertainty, forces n = 0 or 3. Only the ordinary three charged generations or their simultaneous conjugate survive among **all 32** rosters. This conclusion uses the original upper budgets; the supplementary lower-slope measurements in the table are optional for this test.

A balanced coherent two-path detector provides a simpler observable. The comparison arm applies the joint command V = U⊗U†. Its bright probability is one for V = 1 and ¼ for either of the other two allowed phases, giving **B = (1 + 3p)/4**. Thus a calibrated bright probability strictly above **2/3**, or below **7/12**, excludes every mixed roster. Either bound must clear the combined uncertainty in preparation, misses, fringe gain and background. A bound on total-variation error of the pair sample adds directly to the probability uncertainty.

Two controls matter. If the conjugation choices are independently unbiased, even the ordinary roster gives p = ½ and B = ⅝. Conversely, drawing the same family for both components with the same conjugation can give p = B = 1 on a mirror-mixed roster while each arm’s individual marginal remains exactly uniform. The prospective reading needs an independently qualified product source, shared phase reference and coherent comparison; agreement of the singles rates cannot qualify the pair sampling. Even independent component draws and individually fair conjugation choices can conceal a source correlation. Let each arm conjugate by its sampled sign times the same fair random sign. The two resulting signs always agree. The test needs the relative conjugation to be independent of the pair of identities. The conclusion predicts gauge representations. A lightest charged-lepton mass or the spin of a repaired excitation requires a separate observation.

Run `python3 -IBS count.py` to verify the roster enumeration, mirror alternatives and the sharp pair thresholds.
