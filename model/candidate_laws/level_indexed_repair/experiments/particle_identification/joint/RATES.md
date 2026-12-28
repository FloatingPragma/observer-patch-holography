# Which neutral field can two rate measurements identify?

A conditional test can identify the electromagnetic field direction **before either probe is named as the electron**. Send the same neutral mode into two independently calibrated probe channels. In each channel compare its interaction rates for the left and right chiral components. If the two rates agree within each channel and the two right-handed rates differ between channels, the field lies on the photon line. This uses reduced rates on one absolute calibration: remove measured flux, kinematics, efficiencies and any unresolved multiplicity or form factors before comparing the four numbers. A pair of raw counts or identical zeroes cannot establish the premise. [Finite current theorem](Current.lean) · [Electroweak representation and scalar coupling](../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1779)

An independent scalar conversion can check which weak doublet and singlet belong together. On the specified exterior roster one central rotation resolves every wrong relative weight, including an exchanged pair that would otherwise give a false photon identification. [Pairing test and false positive](weak_weights/CENTRAL.md)

### Why two probes work

Assume the minimal real neutral current in the canonically normalized weak and hypercharge basis for a mode \(aW^3+bB\), with positive couplings \(g,g'\). Each enrolled channel joins a left doublet component to a right singlet through the neutral component of the same weak doublet or its conjugate. Their weights are \((T_3,Y)_L=(t,y-t)\) and \((T_3,Y)_R=(0,y)\), where \(t=\sigma/2\), \(\sigma=\pm1\). These weight **differences and couplings** must apply to the actual probes. Their absolute hypercharges and mass eigenvalues can be unknown. Put \(d=(ga-g'b)/2\). Then \(J_L-J_R=\sigma d\). With \(r_i=\sigma_i J_{Ri}\), the difference of left and right reduced rates in channel \(i\) is

\[
 D_i=(r_i+d)^2-r_i^2,\qquad
 (D_1-D_2)(r_1+r_2)=2d(r_1^2-r_2^2).
\]

Equal chiral rates on one probe allow both equal and opposite signed amplitudes. Two probes with unequal right rates and \(D_1=D_2=0\) force \(d=0\). The nonzero neutral field is on \((a,b)=s(g',g)\). The electroweak mass form vanishes there under the stated vacuum hypothesis. Dividing their right rates, with a nonzero denominator, gives the squared ratio of the two probes’ electric charges. The sign of that ratio requires another comparison. A second probe with the same charge magnitude, such as another ordinary charged lepton, does not supply the required separation.

For an example with unnormalized field amplitudes, take \(g=g'=b=1\) and two lower-doublet channels with singlet hypercharges −1 and −1/3. The first gives left and right rates (1,1) at either \(a=1\) or \(a=-3\). On the second, the pairs are (1/9,1/9) and (25/9,1/9), respectively. These are calibration predictions in the stipulated interaction.

If \(|D_i|\le\epsilon_i\) and the right rate readings guarantee \(\big||r_1|-|r_2|\big|\ge\Delta>0\), then \(|ga-g'b|\le(\epsilon_1+\epsilon_2)/\Delta\). Divide by \(\sqrt{g^2+g'^2}\) to bound the amplitude in the orthogonal Z direction. Propagate uncertainties in the calibration, couplings and prepared mode as well as counting errors. The proof allows either sign for either response.

### A common mixture of pulses

The field can vary from pulse to pulse and have complex amplitudes. Give the four chiral measurements the **same incident ensemble** and common calibration. Put \(v=g'b\), \(d=(ga-v)/2\) and \(\alpha_i=\sigma_i y_i\). If the reduced rates measure mean squared current amplitudes, the right rate is \(R_i=\alpha_i^2\langle |v|^2\rangle\). Its left-minus-right difference is

\[
D_i=S+2\alpha_i C,\quad S=\langle|d|^2\rangle,\quad C=\operatorname{Re}\langle v^*d\rangle .
\]

Consequently \((\alpha_1-\alpha_2)S=\alpha_1D_2-\alpha_2D_1\). Distinct right rates and two exact equalities force \(S=0\). Every pulse of positive weight is then on the photon line, allowing zero-amplitude pulses. Even an unknown mixture of opposite Z amplitudes cannot hide a nonzero Z intensity this way. With measured bounds \(|D_i|\le\epsilon_i\),

\[
 S\ \le\ \frac{\sqrt{R_1}\,\epsilon_2+\sqrt{R_2}\,\epsilon_1}{|\sqrt{R_1}-\sqrt{R_2}|}.
\]

Use upper bounds for the numerator and a positive lower bound on the denominator when the right rates have uncertainty. The corresponding upper bound on **mean squared Z amplitude** is \(4S_{\rm max}/(g^2+g'^2)\). An incident intensity standard is needed to express this as a fraction. If a detector preferentially samples different mixtures, the two channels can have different \(S\) and \(C\); equal measured rates then need not select a common field. [Finite mixture and error bound](RateMixture.lean)

A control using the two example probes makes the common-beam requirement testable. At \(b=1\), selecting \(a=-3\) only for the first probe and \(a=-1/3\) only for the second produces two apparent equalities, although neither beam is on the photon line. If both probes see the same fraction \(p\) of the first beam, their rate differences are \(-8(1-p)/9\) and \(8p/3\). At least one has magnitude \(2/3\) or greater, even when the mixture is unknown. The bound is attained at \(p=1/4\). Random allocation of all enrolled emissions across probe and chirality settings, with calibrated acceptance and recorded misses, is one way to test this selection effect.

The [field-direction proof](Current.lean) and [finite-mixture proof](RateMixture.lean) can each be checked with `lake env lean` from the repository’s `Lean/` directory, passing the path to the respective file.

The [late-choice exposure](weak_weights/late_choice/README.md) realizes common enrollment on one receiver’s clock. Both sources reach the same station before it chooses a setting. A pilot on separate exposures correctly predicts all three excess outputs. Inserting the same pilot during readout moves every marginal count to the next door.

### What the Level 202 observers have measured

One receiver's work readings on nine pairs of signed sources and probes fail the simplest single-charge product model even on one guide. A separate probe can discriminate two histories of a target at the same station while a donor-free preparation reproduces every detector word. Neither instrument separates chiral components or establishes the proportionality between its readings and a squared neutral-current amplitude. The rate test specifies an observable that would identify the field under its premises. Identifying a photon further requires tying a counted transverse emission and its energy–frequency response to that measured field. [Work controls](../matter/signed/repeated_incidence/matched_probe/neutral_sources/README.md) · [Same target and donor-free comparison](rest_transfer/crossed/README.md)
