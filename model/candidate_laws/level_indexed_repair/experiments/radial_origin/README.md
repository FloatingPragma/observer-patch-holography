# Does Ada have to know where the source is?

**On the mounted chamber, three energy readings let Ada and Bea predict the fourth without being told the source’s centre, coupling, energy zero or the length of a bin.** The inverse-distance potential passes. An inverse-squared-distance **potential**, with its own freely fitted centre and strength, misses. These are two physical descriptions of the chamber. Both have three adjustable parameters. This is a retrospective reserved-reading test on archived data.

### What the observers receive

Ada (0) and Bea (5) independently decode the signed impulse words from four aperture settings on a bounded Level 202 preparation. The relative spacings of the four settings are supplied in the ratio 1, 2, 4. With the first setting labelled zero, the positions are therefore 0, 1, 3, 7 in units of the first gap. The calibrated signed-word readout gives a deterministic error at most 0.002334 per energy. A common kinetic contribution cancels in differences. Only the first three settings enter either forecast.

| Original chamber | Ada’s credit | Bea’s credit | What is available |
|---|---:|---:|---|
| First setting | 43,885 | 88,266 | First signed energy |
| Second | 47,581 | 95,610 | First work difference |
| Third | 51,277 | 102,954 | Second difference, source-position interval and forecast |
| Fourth | 54,973 | 110,298 | Reserved work **0.12065–0.13000** in chamber units |

The inverse-distance account predicts **0.12097–0.12915**. One choice of parameters fitting the centres of the first three readings predicts the fourth energy to within **0.000326**, below the single-reading error. Every inverse-squared-distance fit to the first three predicts **0.09182–0.09935** for the reserved difference. Even its upper bound lies below the measured lower bound. The independent whole Level 4 delivery and all three changed-apparatus controls, including shifting the energy zero, give the same discrimination. Repeated transport of identical words supplies one measurement of the apparatus, regardless of how many readers receive it.

### Finite implication

Write the inner radius as an unknown positive number \(d\) of first gaps. For the model \(E(x)=C-A/(d+x)\), let \(w=E(1)-E(0)\), \(v=E(3)-E(1)\), and \(q=v/w\). Finite subtraction gives

\[
q=\frac{2d}{d+3},\qquad d=\frac{3q}{2-q},\qquad E(7)-E(3)=v\frac{2(d+1)}{d+7}.
\]

The first three original readings locate the inner radius within **0.9633–1.0381** first gaps, conditional on this shape. The prediction calculation has no source-position input. In the competing model \(E(x)=C-A/(d+x)^2\), the first ratio and the ratio of the last two work differences are

\[
q=\frac{4d^2(d+2)}{(2d+1)(d+3)^2},\qquad
\frac{E(7)-E(3)}{v}=\frac{2(d+5)(d+1)^2}{(d+2)(d+7)^2}.
\]

Both increase on \(d>0\). Their derivatives have positive numerators \(12d(d+1)(3d+4)\) and \(6(d+1)(d+3)(3d+11)\) over positive denominators. Rational bisection encloses every possible fit. The verification propagates the uncertainty of each energy, permits shared middle entries, computes a single compatible inverse-distance fit and checks a linear control. The printed intervals above are rounded outward.

The sketch team independently checked the same readings using the cross-ratio. If the energies at the four positions are \(a,b,c,e\), then \((c-a)(e-b)/[(e-a)(c-b)] = 9/7\) for the inverse-distance model. This gives the same fourth energy directly without even estimating the centre. In the steeper model, the observed first ratio bounds the centre distance below three first gaps. Its cross-ratio is then below 81/65, which lies below the minimum compatible with the four measured energies. The code evaluates the corners of the four disjoint error intervals with exact fractions.

### Which premise remains

For **OW-20**, the source position as a separate calibration drops out of this shape comparison. The relative aperture spacing, signed energy response, stationary interaction and identity of the four preparations as samples of one radial profile are supplied. Predicting the elementary coupling independently still requires identifying and normalizing the same mobile charge. Four radii cannot force the potential between them. For **OW-31**, the changed-tail chamber already provided a concrete control. It kept all 28 impulse codes while losing the peaks in two of four predicted optical bands. A spatially independent binding measurement or theorem is still needed to transfer the static work law to the whole atom. [Tail control](../../openwave/chamber/tail.json)

From this directory run `python3 -B check.py`. It verifies the original book fingerprint and reads Ada and Bea separately for every preparation before comparing their clocks and predictions. [Signed books](../../openwave/chamber/books.json) · [Energy decoder and error bound](../../openwave/chamber/read.py)

[Replay this comparison in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=radial-origin)

Ada and Bea can now measure the aperture spacings on independent source-off copies. Two different potentials give identical work codes. A scan of 160 ordered actuator steps distinguishes their held predictions even through a deliberately nonlinear grating. [Independent ruler and its controls](independent_ruler/README.md)
