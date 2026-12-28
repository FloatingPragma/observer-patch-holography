# Can an enclosed flux distinguish neutral radiation from charged matter?

**The two-input Level 202 loop cannot identify the neutral fraction from assignment fringes alone, even with every source combination and every flux.** A calibrated split and recombination of *one travelling excitation* would answer a different question. On a bounded charge roster, its two output quadratures can determine the sign and the neutral population. [Native route books and existing holonomy calculation](../loop/README.md#what-could-make-the-two-assignments-interfere) · [Finite path-character theorem and physical premises](../../../../../../../Lean/Screen/HolonomyInterference.lean)

### An exact ambiguity on the paid loop

The [reader](read.py) replays the two-input books. In all 54 joint launches the two possible arm assignments for fixed source-to-capture pairing differ by one traversal of the six-edge circuit for one input and the opposite traversal for the other. Each of the 108 serial launches has a unique matching. The native ternary hand increments sum to 2 on *both* arms. The receivers have no calibrated electromagnetic flux setting or fringe quadrature. The conditional relative phase for joint assignments is \((q_L-q_R)\theta\), where \(q\) is an integer charge in a separately established unit and \(\theta\) the flux angle for that unit.

Even grant the joint loop a perfect detector of that relative phase. Give a source whose measured residue is \(d\in\{-1,0,1\}\) either of two unresolved charge distributions. Take independent \(X_1,X_2\), each equal to −3 with probability 2/3 or +6 with probability 1/3. Preparation A has charge \(d+X_1+X_2\); B has \(d+X_1-X_2\). Both have mean \(d\) and each individual charge reduces to \(d\) modulo three. For independent left and right draws, the **entire distribution of \(q_L-q_R\)** agrees between A and B on all nine donor combinations: the difference contains two independent copies of \(X-X'\) in either case, and this difference has a symmetric distribution. Yet at \(d=0\), A has **no neutral constituents**, and B has **5/9 neutral**. This control preserves every native source label and requires no choice of probabilities for the book’s four matchings.

### A held single-traveller measurement

Split the *same* enrolled traveller coherently between two paths around an independently calibrated localized flux \(\Phi\), then recombine at one detector. Fix the loop orientation with a known signed standard. For charge \(q e_*\) the calibrated minimal electromagnetic coupling gives the relative phase \(q\theta\), with \(\theta=e_*\Phi/\hbar\). The flux period for this unit is \(h/e_*\); no quantization of the source’s allowed flux settings is presumed. The charge unit and the roster need independent support. For a roster including fractionally charged objects one must choose an appropriate smaller unit. [Laboratory shielded-flux experiment](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.56.792)

For an unresolved charge-preserving measurement let \(p_q\) be the enrolled fractions. Calibrate a common positive visibility \(V\), phase reference and acceptance for those sectors. The bright-port probability at reference phase \(\delta\) is \([1+V\operatorname{Re}(e^{-i\delta}C)]/2\), where \(C(\theta)=\sum_q p_q e^{iq\theta}\). Opposing reference phases at 0 and \(\pi\) determine the real quadrature; those at \(\pi/2\) and \(3\pi/2\) determine the imaginary one. Include missed events and hold the source mixture fixed. An unknown charge-dependent visibility weights the bright populations differently. Calibrate the flux with a separate source and standard, check reversal and zero flux, and control field leakage, path-dependent forces, delays, other phase couplings and retained which-path reports. A recorded route mark supplies none of these phase measurements.

**Held contrast:** on the \(d=0\) preparation at \(\theta=\pi/6\), A predicts \(C=(-3+4i)/9\) and B predicts \(C=5/9\). The ideal in-phase bright fractions are **1/3 and 7/9**. For visibility \(V\) their difference is \(4V/9\). The joint assignment fringe still agrees exactly.

### Reading charge and its sign

On the independently verified roster \(q=-1,0,+1\), an in-phase detector at \(\theta=\pi\) has **bright fraction exactly \(p_0\)** at unit visibility. Both charged signs are dark there. To resolve both signs as well, one flux angle \(2\pi/3\) suffices for the complete mixture. From its two quadratures,

\[
 p_0=(1+2\operatorname{Re}C)/3,\qquad p_{\pm}=(1-\operatorname{Re}C)/3\ \pm\ \operatorname{Im}C/\sqrt3.
\]

For \(|q|\le B\), take \(M=2B+1\) and measure \(C_j=C(2\pi j/M)\) for \(j=1,\ldots,B\). The zero-flux normalization is one and negative frequencies are complex conjugates. Finite Fourier orthogonality gives

\[
 p_q=\frac{1+2\sum_{j=1}^{B}\operatorname{Re}\!\left(C_j e^{-2\pi i jq/M}\right)}{M}.
\]

Simultaneous complex measurement errors \(\epsilon_j\) imply uncertainty at most \(2\sum_j\epsilon_j/M\) in each fraction. A flux-angle uncertainty \(\Delta\theta_j\) adds at most \(B\Delta\theta_j\) to \(\epsilon_j\). On a single grid angle the shortfall \(1-\operatorname{Re}(e^{-2\pi i q_0/M}C_1)\) bounds the fraction outside a proposed pure charge \(q_0\) after division by \(1-\cos(2\pi/M)\). Without the bound, charges differing by \(M\) give identical readings on the entire grid: a charge \(M\) exactly imitates zero. A calibrated neutral response tests electric charge of this travelling class. Photon identification also requires massless transverse electromagnetic quanta; electron identification requires the negative charged-lepton sector, spin and rest mass. [Two-angle mass-shell comparison](../../joint/pair_line/TWO_ANGLES.md) · [Charged-lepton field comparison](../../joint/weak_weights/LEPTON.md)

An independent bound on the **mean square electric charge** can identify or bound the true neutral and negative-unit fractions even when the integer charge roster is unbounded. On an enclosed, calibrated source a positive field-energy budget can supply this second reading. [Sharp finite bound and controls](MOMENT.md)

Run `python3 -IBS read.py` for the native route checks, both charge alternatives, the single-traveller forecast and exact finite-grid checks.

A second relative reading can distinguish the two unresolved charge distributions above if the first reference is kept. Observer 5 performed this comparison on three resident payment slots. The conditional histogram, reference-renewal control and independent charge calibration needed for applying it to particles are given in the [shared-reference experiment](../../../../openwave/charge_profile/shared_reference/README.md).
