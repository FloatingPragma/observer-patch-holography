# What the same-path clock readings imply

Let A be the local reference experiment and B the distant receiver looking at the same emitter. Each observer reads a spectral period and the e-fold time of a separately prepared polarization transient against that observer’s own clock. Define

$$
1+s=\frac{T_B}{T_A}=\frac{\omega_A}{\omega_B},\qquad
1+z_t=\frac{\tau_B}{\tau_A}=\frac{k_A}{k_B},\qquad
Q=\frac{1+z_t}{1+s}.
$$

Thus \(Q>1\) means the measured duration stretches more than the observed spectral period. The following implications apply to the specified laboratory preparations of Mamenas–Visser.

## 1. Two distinct native responses

An active visit to the first incident seam rotates its three-dimensional material through angle \(0<\gamma<\pi\). The axial line and positive-phase line have eigenvalues \(1,e^{i\gamma}\). A second incident seam drives a population transfer between them in either direction. Sharp readout followed by the reference turn and the same sharp readout repeats the recorded label with probability one. Preparing their coherence instead gives two Ramsey quadratures whose complex signal advances by \(e^{i\gamma}\) per active visit. Removing that coherence leaves a constant record. [Source and timing measurements](detector-records.json) · [Native switching measurements](shared-lines.json)

For the transient, independently choose one of five incident rotations at each active visit. Opposite circular preparations give a signed spin polarization. Write \(\lambda\) for the largest real eigenvalue in \((0,1)\) of their equally weighted mean, and \(v\) for its real unit eigenvector. The difference of the two mean spin records after \(n\) active visits is proportional to \(\lambda^n v\). This averages pure recorded histories. A fixed seam preserves the norm of each spin. All five rotations have the same angle within a triplet. Rodrigues’ formula, with rotation axes \(a_j\), therefore gives

$$\lambda=v^\top \bar R v=\cos\gamma+(1-\cos\gamma)\frac15\sum_j(v^\top a_j)^2\ \ge\ \cos\gamma.$$

Port-dependent axes and eigenvectors come from the registered seam matrices. The lab supplies the uniform sampling and the reference preparations. [Native modes on every port](native-predictions.json) · [Executable law](../../../candidate.py)

## 2. A common clock and a physical gateway

At a lab clock seam the recorded negative SWAP sign has probability \(p=(1-|\langle u,v\rangle|^2)/2\). A common rotation of its two stocks preserves their overlap. The clock continues from the material produced by the first archived internal sweep. A disjoint emitter seam with an opposite-sector partner signs negatively with probability \(p_D=1/2\). The two receive independent equal-rate service opportunities, as specified in the experiment. Conditional on a change in either clock, the next event is a reference tick with probability \(1/(1+t)\), where \(t=p_D/p\). Thus the number of source turns before one reference tick has a geometric distribution on the nonnegative integers.

For an active-tick mode \(u\), first-step conditioning gives \((1+t)F_t(u)=1+tuF_t(u)\), hence \(F_t(u)=1/[1+t(1-u)]\). After \(m\) reference ticks the mode is \(F_t(u)^m\). An independent unit-rate gateway offer adds a common capture factor \(F_{p_D}(u)\), which cancels upon comparison with the zero-stop measurement. A cold second relay retains the captured value. Time-tagging the delivered markers instead yields an affine mean arrival time \(2pn+\text{constant}\) at source stop \(n\). In this latter estimator, the two independent markers have exactly the same stretch. [Direct service-by-service histories](detector-records.json) · [Tagged arrivals](tagged-records.json)

At the gateway the fresh receiving stock carries a Ramsey projector \(P\). The negative sign has probability \((1-\mathrm{tr}(\rho P))/2\). Its conditional native rotation \(U\) gives a terminal click outside \(P\) with probability \(g=1-|\langle P|U|P\rangle|^2\), where the ket denotes the prepared ray. The other sign leaves the terminal stock at \(P\). The single-link click probability is \(g(1-\mathrm{tr}(\rho P))/2\). A cold continuation multiplies that signal by the next measured \(g_j/2\). Differences between opposite preparations remove the offset, and independent calibrated contrasts remove each gain. Every enrolled source, failed transfer and silent terminal enters its count. A gate with \(g=0\) can record a SWAP sign without registering a spectral signal at its terminal. [Calibration and counting implementation](measure.py)

## 3. The direction of the effect

Set \(a=1-\cos\gamma\), \(c=\sin\gamma\), \(d=1-\lambda\). The first section implies \(0<d\leq a\) and \(a^2+c^2=2a\). The angle of the stopped spectral mode and the log attenuation of the stopped polarization are

$$
w(t)=\arctan\!\frac{ct}{1+at},\qquad k(t)=\log(1+dt).
$$

Both increase with \(t\). Their derivatives are \(w'=c/(1+2at+2at^2)\) and \(k'=d/(1+dt)\). For \(0\le x<y\), the sign of \(w'(x)/k'(x)-w'(y)/k'(y)\) is the sign of

$$ (y-x)\big[(2a-d)+2a(x+y)+2adxy\big]>0.$$

Both modes vanish at zero. Cauchy’s mean value theorem on \([0,x]\) and \([x,y]\) consequently makes \(w(y)/k(y)<w(x)/k(x)\) for \(0<x<y\). A positive spectral redshift requires \(t_A>t_B\) since \(w\) increases. Substituting in the definition of \(Q\) proves **\(s>0\Rightarrow Q>1\)**. Equal rates give \(s=0,Q=1\). Lean checks the stopped-mode algebra, both derivatives, the interval inequality and its conclusion for every admissible \(a,c,d,t_B,t_A\). The native-source and gateway identities are derived above and checked against the executable instrument. [Machine-checked inequality](ClockTransfer.lean) · [All selected paths](native-predictions.json)

## 4. A local offset on top of an expanding path

Suppose an independent common dilation \(A>0\) acts on both completed marker records. It multiplies \(1+s\) and \(1+z_t\) by the same factor, leaving \(Q\) unchanged. A small intrinsic **blueshift** can consequently give \(Q<1\) even when the *total* observed redshift is positive. If the dilation instead slows the source *before* stopped-clock sampling, it replaces \(t_B\) by \(t_B/A\) in section 3. In that ordering the sign theorem applies directly to the total measured shift. The two models describe different orders of physical operations. The experiment measures the intrinsic part; the common astronomical dilation in this comparison is a specified input. [Composition test design](COMPOSITION.md) · [Census](common-stretch-native.json)

There is an independent two-line check on the completed-marker interpretation. Let \(x=\tan(\gamma/2)>0\). The intrinsic phase is

$$w(t,x)=\arctan((1+2t)x)-\arctan x=\int_1^{1+2t}\frac{x}{1+v^2x^2}\,dv.$$

For \(0<x_1<x_2\), the ratio of the integrands is \((x_1/x_2)(1+v^2x_2^2)/(1+v^2x_1^2)\). This strictly increases for \(v>0\). The ratio of its accumulated integrals from 1 therefore strictly increases with the upper endpoint. Equivalently, \(w(t,x_1)/w(t,x_2)\) strictly increases with \(t>0\). Equal fractional redshifts of the two distinct lines on a single path then require \(t_A=t_B\). This also forces \(Q=1\). An independent common dilation cancels out of the line comparison. Finite measurement precision permits some line disagreement. The census measures how much accompanies the conditional near-one-percent examples. [Two-line proof](Achromatic.lean) · [Selected route with independent counts](selected-offset.json)

The BAO ruler tests an additional identity. Let \(L\) denote the intrinsic period stretch and \(D\) the intrinsic duration stretch. When the total spectral and timed stretches are \(AL\) and \(AD\), the clock comparison gives \(Q_{\rm time}=D/L\). The actual geometric conversion is \(Q_{\rm geom}=A/(AL)=1/L\). Their equality requires \(D=1\). In the same-emitter preparation, \(Q_{\rm geom}<1\) implies \(L>1\), hence \(Q_{\rm time}>1\) by section 3. Thus it is impossible for both quantities to give the required below-one correction even on a single line under any common \(A\). This implication is also checked in Lean. The distinct-environment preparation can change the line-driving rates while keeping the independently calibrated duration drives and lifetimes equal. That is a physically different way for *both* clock and ruler comparisons to have the required sign. [Simultaneous geometric and clock test](geometric-sky.json) · [Observed separate-drive example](environment-geometry-example.json)

## 5. Conditions for an astronomical inference

The survey comparison assumes spectral \(s\) labels galaxies and a standardized duration traces the scale factor, \(1+z_{\rm geom}=1+z_t=(1+s)Q(s)\). At the fixed level-202 amplitude, one fitted comparison uses \(1+z_{\rm geom}=(1+s)^b\), giving \(Q=(1+s)^{b-1}\). That comparison requires \(b<1\) under the stated flat background, ruler, CMB and prior assumptions. Section 3 rules out obtaining the required sign when the same-emitter sampler supplies the entire observed shift. Section 4 identifies a different test when expansion and an intrinsic offset both contribute.

This sign result depends on reading the two responses of one emitter with the same sampling clock. Calibrating different materials at source and receiver introduces two drive ratios and allows either sign. The full frozen material census measures the size and scatter of that effect. An astronomical prediction would further require a physical emitter population, propagation over a distance ladder, a standard duration, and their relation to the CMB and the sound ruler. The tests here measure native spectra and durations in prepared observers. [Population experiment](environment-predictions.json) · [Astronomical comparison](sky-comparison.json) · [DESI data and likelihood](https://arxiv.org/html/2503.14738v1)
