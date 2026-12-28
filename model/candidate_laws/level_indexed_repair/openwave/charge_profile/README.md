# OW-14 · What would convince Ada that a neutron has a charged interior?

Ada can answer the two parts of this row without measuring two absolute masses or drawing a point-by-point picture of charge. One isolated transition can order the masses. On the same identified neutral species, a signed electric scattering measurement can establish a positive inner response and a compensating negative outer response. The length scale and the spatial convention belong in the result. Our native experiment measures compensation on a prepared ternary inventory. Whether the electric probe sees that compensation remains open.

| Comparison | Established | First remaining physical premise on this law |
| --- | --- | --- |
| Neutron and proton masses | An isolated massive daughter plus additional future-directed output with strictly positive energy forces a strictly heavier parent. | Tag the neutral parent and proton daughter independently and close their four-momentum ledger through the release. The existing [matched recoil comparison](../recoil_comparison/README.md) gives a second route. |
| Signed core and shell | The signed neutral slope gives opposite responses at two finite resolutions. The filter and its resolution are specified [below](#two-probe-resolutions). | Measure a signed elastic response at a calibrated transfer on that same neutral species. Establish common electric reference, acceptance and radial interpretation. [Detector control](sign/README.md) |
| What the reference law already returns | On a whole Level 0 sphere, observer 8 reads +1, one paying neighbour reads −1, and their four-station enclosure reads zero in the calibrated inventory. Moving the payment moves the negative reading. | Funding the centre with a preturned neighbour reproduces every later assay and probe word in the comparison while the measured shell *change* is zero. Identify an electric response that travels with the tagged target. [Preparation, clocks and matched sham](nested/README.md) |
| Earth comparator | A terrestrial charge-radius measurement gives the sign of the low-transfer slope. Polarization data give signed samples and test two specified windows. A withheld measurement exposes an interpolation error. | These data identify the measurement for comparison. The simulated observers must make their own prediction and error budget. [Data, uncertainties and held test](empirical/README.md) |

## One transition orders the masses

Bea records the incoming parent, the identified proton and the other deposits in one isolated decay. Use units with $c=1$. Suppose a calibrated ledger on those records gives $P_n=P_p+K$, the proton is future timelike and the remaining output is future causal with $K^0>0$. Then

$$
m_n^2-m_p^2=2(E_p K^0-\mathbf p_p\cdot\mathbf K)+K^2
\;\ge\;2(E_p-|\mathbf p_p|)K^0>0 .
$$

Thus $m_n>m_p$ on any common positive energy scale, in any of these calibrated frames. An externally funded transition can violate the ordering inferred this way. Conversely, failing to catch a neutral daughter need not spoil the inference if an independent bound certifies a future-causal residual and isolation. A positive number of paid service tickets alone supplies neither condition. The neutral parents selected for this test and for scattering must have the same species identification. [Finite ledger theorem](Profile.lean)

## Two probe resolutions

Work in a specified elastic scattering convention. Let $s=Q^2$ be **squared momentum transfer** in GeV², and let $G(s)$ be the signed neutron electric Sachs form factor in units of the positive elementary charge. The scattering direction, incident population and polarization or interference standard have to be calibrated. Equal unpolarized yields can conceal opposite electric signs.

Neutrality gives $G(0)=0$. The conventional mean-square charge radius is $-6(\hbar c)^2 G'(0)$ in fm². There is an economical way to measure the slope. If the same multiplicative probe factor occurs in the extracted neutron and proton electric amplitudes at each transfer, their ratio is $G(s)/G_p(s)$. With $G_p(0)=1$ and continuity, its slope at zero is exactly $G'(0)$. An extended proton and a running common coupling are allowed. At finite transfer the full neutron response still needs the proton calibration there. Changes of species-dependent acceptance, magnetic contamination or final-state corrections must be bounded separately. Earth neutron-transmission measurements provide an independent low-transfer comparison. [Measured slope and polarization data](empirical/README.md)

Sample a transfer $Q=at$, with fixed apparatus weight
$$
g(t)=\begin{cases}3t/16&0\le t\le2,\\1/t-t/16&2<t\le4.\end{cases}
\qquad S(a)=\frac1{\log 2}\int_0^4 g(t)G((at)^2)\,dt .
$$

The narrower **spatial** filter uses $a$, the broader one $a/2$. Their signed annular reading is $S(a/2)-S(a)$. Both use a finite momentum band. They can be assembled from signed detector responses on equally identified targets, without assigning a density to any screen cell.

Why do these settings measure a core and an annulus? In the three-dimensional spherical Sachs convention a shell at radius $r$ has response $j_0(Qr)=\sin(Qr)/(Qr)$ in natural units. Its weight in the inner reading is
$$
W(x)=\frac1{\log2}\int_1^2\mathrm{sinc}^2(ux)\,\frac{du}{u},\qquad x=ar .
$$
This follows by substituting $\mathrm{sinc}^2(y)=\int_0^2(t/2)j_0(ty)\,dt$ and exchanging the two integrals. $W(0)=1$, $W(\infty)=0$ and $W'(x)=-x\,\mathrm{sinc}^4(x)/\log2$. Thus the inner weight is positive and decreases with radius. The outer-minus-inner weight $W(x/2)-W(x)$ is nonnegative, vanishes at the origin and tends to zero at large radius. A negative response with that latter weight resolves a negative outer contribution. This comparison refers to the specified reconstruction on the observers’ records. Transverse light-front charge and point density at the origin answer different questions. [Terrestrial comparison of spatial conventions](empirical/README.md)

**A negative mean-square radius suffices at some finite resolution.** The normalized mean of $t^2$ is $3/\log2$. If $G'(0)=l>0$, then as $a$ decreases, $S(a)/a^2\to3l/\log2$ and $[S(a)-S(a/2)]/a^2\to9l/(4\log2)$. Hence there are finite settings with a positive inner reading and a negative annular one. For a preselected band, a sufficient error certificate is $|G(s)-ls|\le\delta s$ over the sampled transfers with $5\delta<3l$. The same two-sign implication holds for a finite menu with common nonnegative weights and nonzero mean squared transfer. If that menu approximates the radial filters, include its integration error in the reported margins. A slope sign alone supplies no chosen length scale, signal-to-noise ratio or pointwise centre. [Lean proof of the finite guard and signed cuts](Profile.lean)

For a finite shell representation write $M_2=\sum q_i r_i^2$ and $B_4=\sum |q_i|r_i^4$. The narrow-minus-broad response has leading term $-3a^2M_2/(8\log2)$ and error at most $5a^4B_4/(32\log2)$. Integrate $W'$ between $ar_i/2$ and $ar_i$, using $0\le1-\mathrm{sinc}^4 x\le2x^2/3$. This last inequality follows from $1-\mathrm{sinc}(x)\le x^2/6$ and $|\mathrm{sinc}(x)|\le1$. The single-window error around $-a^2M_2/(2\log2)$ is at most $a^4B_4/(6\log2)$. Thus $a^2B_4<12|M_2|/5$ and $M_2<0$ certify both signs. Use $r$ in GeV⁻¹ for $a$ in GeV. On finite neutral ordered cuts, summation by parts also proves that a negative second moment forces at least one positive enclosed charge, with negative compensation outside it. [Finite-cut proof](Profile.lean) · [Independent numerical checks](window.py)

**A pointwise interpretation would give a false result.** In length units $R$, take +1 on a shell at $5R/2$ and −1 at $3R$. Add either sign of $(5,-8,3)/4$ at $(R,2R,3R)$. Both alternatives have the same total charge, the same $M_2=-11R^2/4$ and exactly the same form factor at *every* $Q=j\pi/R$ for positive integer $j$. The first common sample is nonzero, $2/(5\pi)$. Yet their innermost occupied shells have opposite charge. This is a control on what a slope and a whole grid of scattering data can identify. [Executable pair](window.py)

## Which probe could discharge the premise?

A direct work measurement provides an independent test of the electric dictionary. Suppose Ada and Bea establish a weak, reciprocal Coulomb work response on the tagged sources and calibrate their angular coverage and ranges. Compare the angular-mean probe potential at two radii $a<b$ to the same difference for a central unit reference charge. A charge at radius $r$ contributes the weight

$$
K_{ab}(r)=\frac{1/\max(a,r)-1/\max(b,r)}{1/a-1/b}.
$$

The formula follows by averaging the inverse separation over directions. This filter equals one up to $a$, decreases to zero between $a$ and $b$ and vanishes beyond $b$. A second interval $c<d$ with $b\le c$ gives a broader inner probe and a nonnegative annulus $K_{cd}-K_{ab}$. If every probe lies outside a compact neutral preparation, all the angular-mean differences vanish. Resolving finer structure requires overlapping probes or finite-transfer scattering. A small fixed set of directions also needs its own angular error bound. These are testable apparatus premises for OW-14 and OW-20.

Start on the available native preparations. Observer 8 and its neighbouring payer already certify a compensating pair. Receiver 11 independently tests a proposed signed probe using a held source combination. On its complete enrollment the putative equal-amplitude cancellation predicts 4 hits in 4 exposures; 11 receives 0. A probe that passes this common-response control, survives the preturned sham, and measures the same identified target across transfers would advance the physical comparison. [Native sign test and finite error bound](sign/README.md) · [Native nested readings](nested/README.md)

Run `python window.py` with SciPy to check the kernels, moments and indistinguishable alternatives. From RER's `Lean/` directory run `lake env lean ../model/candidate_laws/level_indexed_repair/openwave/charge_profile/Profile.lean`. Each linked experiment includes its acquisition, independent reader and controls.
