# A held probe scale for OW-23

**2a · Observer measurement.** Suppose Ada and Bea measure how much the same electric current screens an independently calibrated probe. Two readings and a lower bound on the current’s first spectral threshold already predict an interval for a third reading. This consequence uses the positive dispersion kernel in the OPH coupling paper. Its application to the reference law still requires identifying that current and its response in paid records. [Paper, Eq. (dispersion)](../../../../../extra/fine_structure_constant_derivation.tex#L518)

### The forecast

Use three probe settings with independently calibrated squared spacelike momentum transfers \(0\le x<y<z\). Orient the inverse-coupling reading \(D\) so that positive screening increases it. On the finite spectral menu under test, suppose

\[
D(x)=C+\sum_i w_i\left(\frac{1}{s_i}-\frac{1}{s_i+x}\right),
\qquad s_i\ge a>0,\quad w_i\ge0,\quad \sum_i w_i>0 .
\]

Here \(s_i\) is a squared excitation threshold, \(a\) is an independently established lower bound on every contributing threshold, and \(w_i\) includes the paper’s common factor \(1/(3\pi)\). Use one current, subtraction convention and detector gain throughout. Both observers must use commensurate scales. They can report all four squared scales in \(\mathrm{MeV}^2\), or use joules squared with \(x=c^2|\Delta\mathbf p|^2-(\Delta E)^2\). The forecast is invariant under a common change of squared-scale unit. Independently characterized, scale-dependent corrections and their uncertainty must be accounted for before applying it.

Write \(S_{xy}=[D(y)-D(x)]/(y-x)\). Subtraction gives \(S_{xy}=\sum_i w_i/[(s_i+x)(s_i+y)]>0\). The later slope divided by the earlier one is a weighted average of \((s_i+x)/(s_i+z)\), with those same positive summands as weights. Thus

\[
D(y)+(z-y)S_{xy}\,\frac{a+x}{a+z}
\;\le\;D(z)\;<\; D(y)+(z-y)S_{xy}.
\]

A single line at \(a\) attains the lower endpoint. Lines arbitrarily far out approach the upper one while preserving the two calibration readings by rescaling the strength and choosing the common offset. A proved upper limit \(b\) on the menu improves the upper slope factor to \((b+x)/(b+z)\). A measured slope ratio \(R=S_{yz}/S_{xy}\) also gives \(s_{\min}\le(Rz-x)/(1-R)\). An unenrolled line with nonzero strength matters for any claim about the whole current. [Finite Lean proof](Dispersion.lean)

For exact scales and separated uncertainty intervals \([L_x,U_x]\), \([L_y,U_y]\) with \(L_y>U_x\), use the lower forecast with \(D(y)=L_y,D(x)=U_x\), and the upper with \(D(y)=U_y,D(x)=L_x\). With uncertain scales, take the envelope over their common calibration range. Reserve \(z\) before measuring its response. A certified positive gap between the held reading and \(D(y)\) resolves a change in strength at the stated precision.

### What identifies an onset?

The **production threshold** is the lowest excitation energy that the identified current can create with nonzero spectral weight. Identifying it with twice the lightest charged mass requires a measured or proved allowed pair channel and the exclusion of lower contributing channels. A spatial scale such as \(\hbar c/\sqrt{s_{\min}}\) additionally requires an energy-to-length calibration. A finite lower bound on thresholds alone supplies an interval for the reading.

A different measurable convention is the **half-height scale**. Independently establish the total rise \(H=D(\infty)-D(0)=\sum_i w_i/s_i\) on the stated domain. The fraction \((D(x)-D(0))/H\) is a weighted mean of \(x/(s_i+x)\), strictly increasing from zero to one. Its unique half-height lies in \([s_{\min},s_{\max}]\). On a finite probe menu, consecutive measured fractions straddling one half bracket it. Their errors must exclude one half on the corresponding sides. A single line puts the half-height at its squared threshold. Several lines can separate these two onset conventions.

There is a sharper link to a threshold measured in a separate production experiment. Suppose the line at the lowest squared energy \(a\) carries at least a fraction \(p>1/2\) of the plateau weight (the weights here are \(w_i/s_i\)). The measured fraction at any \(x\) is at least \(p x/(a+x)\), even if the other thresholds are unknown. Consequently

$$ a \le x_{1/2} \le \frac{a}{2p-1}. $$

If independent production and spectral measurements identify an allowed lightest charged pair and give \(p\ge0.9\), the half-height must occur between \(a\) and \(1.25a\). Its associated probe length lies between \(\sqrt{0.8}\) and one times \(\hbar c/\sqrt a\). This forecast uses the measured weight and pair threshold before the held probe reads the coupling. In a reconstruction assigning a spatial core radius, compare that independently ranged radius with this interval under the stated onset convention. The law still has to supply the current, the calibration and the spectrum on the same preparation. A weak line at very low energy can set the first production threshold and leave the half-height far above it.

### Control and standing

In common calibration units, a line \((s,w)=(2,6)\) and two lines \((1,1),(4,10)\) give exactly \(0,1,3/2\) at \(x=0,1,2\). They give **2 and 41/20** at \(x=4\), and their first thresholds differ. For a separate control, adding \(x(x-1)(x-2)\) to the first response preserves those same three readings and changes the held one to 26. This illustrates why the subtraction must be common or independently known. [Exact rational checks](check.py)

**OW-23 boundary.** To apply this implication, identify the current on the same preparation, calibrate the probe scales and response separately from the output, and establish the positive spectral law and its relevant support or remainder. Include a fixed-current, altered-detector control. The native current must also predict the chosen onset and its relationship to the lightest charged excitation to answer the full row. A change in measured routing, source dose, screen level or detector bandwidth alone leaves these links open. This file establishes the finite implication. The numbers in the control are exact mathematical examples.

Run `python3 -IBS check.py` here. From the repository’s `Lean/` directory, run `lake env lean ../model/candidate_laws/level_indexed_repair/openwave/running/Dispersion.lean`.
