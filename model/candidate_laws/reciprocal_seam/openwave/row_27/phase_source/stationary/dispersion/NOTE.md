# Two clocks next to the same neutral source

**Both material clocks slow down, by different fractions.** In the first comparison the shifts are −88.22 and −55.88 parts per million. With a slower source opening one clock speeds up while the other slows down. These are changes of oscillation frequency. They can be distinguished from a change of amplitude and from a common clock conversion.

[Charge records](readings.json) · [Replay](clock.py) · [Independent checks](test_two_material_lines.py) · [Isolated material lines](../medium/autonomous/NOTE.md) · [Electric and radiation kernels](../../../../row_26/vacuum_release/retarded/dispersion/lattice/lattice.py)

The calculation uses the slow, near-field limit below. It describes two stationary spectra on fixed sets of owners. It makes no prediction of a universal clock rate. There is no incident light in this comparison.

## Which observers and which two hands?

At A and B use the [same neutral 16-site inventory](../../../../row_26/vacuum_release/retarded/clock_pair/shield/PROOF.md) on the regular plane, the joint minimum electric field on each charge assignment, the c5 transverse blank and the c4 choice with no extra sector phase. At each station begin with the lowest isolated mode of its [90-word component](../../../../row_26/vacuum_release/retarded/clock_pair/shield/band/NOTE.md). Every incident exchange enters. The labels of the two variable lowers are $ac,ad,bd$. In the uniform colour sums the exchange generator and normalized charge score are
$$
 H=\begin{pmatrix}17&-F/2&0\\-F/2&16&-F/2\\0&-F/2&17\end{pmatrix},
 \qquad Q=\operatorname{diag}(-1,0,1).
$$
The [separate isolated measurements](../../../../row_26/vacuum_release/retarded/cold/source/stress/NOTE.md) give the exchange work $15.65661768$ per unit exposure, adjacent gaps $X=1.34338232$, $Y=0.34338232$ and squared low-to-middle dipole $a=0.20357453$. The replay recovers the gaps and $a$ from the isolated charge counts. In energy order $Q$ has only two links, with squared magnitudes $a,1-a$ at gaps $X,Y$. Thus from the ground mode the score $Q$ reads $X$ and the score $Q^2$ reads $S=X+Y$. The two stations need no colour readout or selection of a final word.

Let $g$ be the plateau exchange exposure per local comparison at B. A takes $\rho g$ per comparison, with $\rho$ set before the test. B counts its own c3 comparisons and reports plateau intervals $t=g\,\Delta n$. The isolated exposure hand and the conversion to comparison counts are supplied. A change of the ratio of B's two frequencies is independent of a common conversion. Use the same schedule and component at A for the range comparison, with no source phase drive. The reference $j=0$ below is a vanishing dipole coupling.

### Reading a frequency without assuming it

Write $n_b,n_c$ for the two lower indicators. For the two hands use $D=n_b-n_c$ and $D=n_b+n_c$. These are $Q,Q^2$ on the component. On fresh copies imprint $e^{i\theta D}$ at B before the opening programme. No operation at A depends on $\theta$. Ramp both rates together down to the plateau, wait $t=0,\ldots,6$ units, then traverse the opening schedule in reverse order, **all with forward evolution**. Record the two lower locations at B and keep all outcomes.

The pulses use the same local charge-phase access as the isolated experiment. There is also a realization in which all colours are the same vector along port zero. Then each charge sector has one word. Swaps of identical colours act trivially, exactly as on the uniform sums. The [test](test_two_material_lines.py) projects all incident swaps on those three words and verifies the same matrix. A [pair of antipodal pulses](../../../../row_26/vacuum_release/retarded/clock_pair/meter/NOTE.md#local-pulses-and-unconditional-transfer) leaves this colour unchanged and gives the lower a phase of the opposite sign to the exposure. Two or three standard exposures per port suffice. This realizes the two hands with a different colour preparation and the same electric readings.

Let $r_\theta(t)$ be half the difference of mean scores at opposite pulse signs. Only harmonics one and two in $\theta$ can occur, since the eigenvalues of $D$ differ by at most two. The impulse derivative is therefore exactly
$$
 u_t=4r_{\pi/3}(t)/\sqrt3-r_{\pi/2}(t).
$$
For a single line $u_t=A\sin(\omega t+\phi)$ the two middle samples determine
$$
 \cos\omega=\frac{u_1(u_0+u_2)+u_2(u_1+u_3)}{2(u_1^2+u_2^2)}.
$$
Use the branch $(0,\pi)$ fixed by the isolated gaps and the norm bound below. Neither a constant change of strength nor the phase of the two ramps changes this estimate. Keep samples 4, 5 and 6 for a prediction.

## Which interaction survives the slow opening?

Let the vector from A to B be $RN$, with $N$ a unit vector in face pitches and both active dipoles vertical. Use $R=bL$, $g=\gamma/L^2$ and send $L$ to infinity at fixed $b,\gamma>0$ and fixed programme in scaled time. Thus the field crossing time is short compared with a cycle of the clocks. First take the regular plane, as required for the isolated prices. Subtract the isolated ground cost in $H$ to obtain $H_0$. For a constant common rate multiplier $d>0$ the limiting generator in B's units is
$$
 M(d)=d(\rho H_0\otimes I+I\otimes H_0)+j Q\otimes Q,\qquad
 j=\frac{4\sqrt3}{81\pi}\frac{1-2N_y^2}{\gamma b^2}.
$$

**The electric coefficient.** The charge table gives dipoles $-(4/\sqrt3)Q\,\hat y$, including every spectator. By the [owner inverse](../../../../row_26/vacuum_release/retarded/release/mesh.py) the joint cross price per comparison is the sum of $q_x q_y K(x,y)/54$. The large-separation kernel is $-(\sqrt3/2\pi)\log r$ up to a constant and lower terms. Indeed the triangular symbol is $3|k|^2/2+O(|k|^4)$ with cell area $\sqrt3/2$. The owner sum gives a factor three. With the actual sublattice offsets, its three shifts about their centroid have zero mean and isotropic second moment. The fourth-order term of the triangular symbol is isotropic too. Consequently after removing the pole the degree-zero term is smooth at the origin. Each remaining term is $O(|k|)$ with derivative bounds of order $m$ given by $O(|k|^{1-m})$. Its Fourier coefficient is $O(R^{-3})$ by dividing into dyadic annuli of radius $s$ and summing $O(s^3(1+sR)^{-4})$ by integration by parts. The log term follows from the two-dimensional Laplacian fundamental solution with a smooth cutoff, with the arbitrary constant dropping out of neutral sums. Taking the mixed dipole difference of the log gives the displayed $j$ after dividing by $g$.

For a check at finite range the replay integrates the second Fourier variable of the triangular inverse first. With $s=\sin(t/2)$, $h=s\sqrt{3+s^2}$ and $z=\cos(t/2)/(1+s^2+h)$, the remaining integrand for $E_{ij}$ is $[\cos((i+j/2)t)z^{|j|}-1]/(4h)$ averaged on $[0,\pi]$. This is the Fourier series of the reciprocal of a constant minus a cosine, with the value at zero separation subtracted. The normalized mixed coefficient on the horizontal is 0.999754, 0.999939 and 0.999985 at 32, 64 and 128 pitches. The maximum **full** entry errors in the same units are 0.459, 0.216 and 0.105. The finite matrices retain larger one-sided terms. The clock results use the limiting matrix.

**Why the transverse field does not add a second term of this size.** Let $J_R$ embed all product opening words with the minimum field and transverse vacuum. After removing the isolated common phase, the free step $D_R$ on these inputs is the identity minus $ig$ times the displayed cross term through $o(g)$. The bounded exchange generator $T_R$ projects on them to the sum of the two isolated exchange generators, with the prescribed weights. Each one-swap vacuum overlap depends only on the local write. The projected sums preserve the colour-uniform subspace. The common diagonal in exchange exposures can be removed.

For clarity, the averaging step must also hold as the stations move apart. Write $A_R=T_R J_R-J_R J_R^*T_R J_R$. In each column only finitely many first exits occur, with a uniform bound on their number. A departing vacuum word has one of the [nonzero isolated detunings](../../../../row_26/vacuum_release/retarded/clock_pair/shield/band/NOTE.md#which-alternatives-survive-one-field-step-between-weak-contacts) plus $O(R^{-2})$ from the other neutral inventory. A nonvacuum term is a translated local displacement with its vacuum part removed. Spatial translation commutes with the free transverse step. Its non-atomic spectral measure is therefore fixed up to a scalar phase rotation. The Cesàro norm tends to zero uniformly in that rotation. Indeed a finite non-atomic measure gives arbitrarily little mass to every sufficiently short arc, and away from the arc the normalized geometric sum is uniformly small. Taking a triangle inequality over the fixed number of terms and columns gives
$$
 \left\|m^{-1}\sum_{\ell=1}^m D_R^\ell A_R\right\|\longrightarrow0 .
$$
For $m\to\infty$ with $mg\to0$, compare a block of actual steps to the embedded evolution by $M(d)$. Expand to first order in $g$ on each step. In the residual sum replacing later full steps by free steps and the earlier projected evolution by the identity costs $O((mg)^2)$ since the exchange generator is bounded on the fixed inventory. The remaining error is $mg$ times that Cesàro norm plus $m\,o(g)$. Telescoping at bounded elapsed exposure proves convergence for each finite piecewise constant schedule. This uses the same assumptions about charged sectors and the plane as the isolated proof. It does not give an error at a specified finite rate or justify extrapolation to fixed $g$ at arbitrary distance.

## Ground energy, imaginary frequencies and the two real lines

Let $A=\rho X$ here denote the source gap. In the product levels with A in its ground mode and B in levels $0,1,2$, the second-order coefficients in $j$ are
$$
 c_0=-\frac{a^2}{A+X},\qquad
 c_1=\frac{a^2}{X-A}-\frac{a(1-a)}{A+Y},\qquad
 c_2=\frac{a(1-a)}{Y-A}.
$$
The perturbation takes the source to its middle mode and steps the receiver up or down by one. Summing the squared matrix elements divided by the initial minus intermediate energy gives these formulas. Reflection of either inventory reverses $j$ unitarily. Away from degeneracies the next error is $O(j^4)$. The two shifts are $(c_1-c_0)j^2$ and $(c_2-c_0)j^2$ in B's angular rates. The ground coefficient is negative, even in direction sign, and vanishes in its effect at the angular node.

The same calculation connects an imaginary-frequency probe to actual spectroscopy. Put $L_d(z)=2d/(d^2-z^2)$, $\Pi_A=aL_A$, and take the receiver responses in increasing energy order,
$$
 \Pi_{B,k}=(aL_X,\ (1-a)L_Y-aL_X,\ -(1-a)L_Y)_k .
$$
For the ground energy,
$$
 c_0=-\int_0^\infty\Pi_A(iu)\Pi_{B,0}(iu)\,\frac{du}{2\pi}.
$$
Partial fractions give $\int_0^\infty L_A(iu)L_d(iu)\,du/(2\pi)=1/(A+d)$. An upward channel gives the correct coefficient directly. A downward channel of squared strength $w$ and gap $d$ gives $aw/(A+d)$ under the same integral. Subtracting **$w\Pi_A(d)$ at the real line** converts this to $aw/(d-A)$. The [independent quadrature](clock.py) checks both pieces. For $\rho=2$ the upper receiver level gives $+0.0535063$ from the integral alone and $-0.0691871$ after including the real line. Omitting it reverses the sign. The integral uses the static longitudinal interaction in this limit. It is separate from the full retarded radiation calculation.

## What B reads

The replay uses 2,000 equal pieces over 400 scaled time units each way. The downward rate multiplier at fractional progress $x$ is $128^{\cos^2(\pi x/2)}$ sampled at piece midpoints. Use $d=1$ for the variable wait. This is a commissioned slow change of both openings. The spectral interpretation can be checked by starting at a sufficiently large multiplier, taking the continuum schedule and making the ramps adiabatic. At large multiplier the input product modes approach the corresponding eigenvectors. Each selected unperturbed level is isolated by more than $2|j|$ at $d=1$ and the separation grows with $d$, so the unit-norm perturbation times $j$ cannot close these gaps. Adiabatic transport out and back leaves only phases. At linear order in the local phase kick just one excited product mode accompanies the ground for each score. This gives the single-line recurrence with an unknown ramp phase. The finite replay evolves the nine amplitudes directly without an adiabatic substitution.

Use $\gamma=(4\sqrt3/(81\pi))/0.04$. The first two nonzero couplings are horizontal ranges $L$ and $2L$ with unchanged exposure and source work. The zero is also obtained by approaching a 45° direction on the chart. Entries are fractional frequency changes in parts per million on B's clock.

| Source multiplier $\rho$ | $j$ | First hand | Second hand | Change in ratio |
|---:|---:|---:|---:|---:|
| 2 | 0 | 0 | 0 | 0 |
| 2 | 0.04 | −88.223 | −55.882 | −32.343 |
| 2 | 0.01 | −5.513 | −3.492 | −2.021 |
| 0.9 | 0.04 | +261.292 | −162.006 | +423.366 |

Across both hands and all settings, the four-sample rates differ from the independent spectral gaps by less than $5\times10^{-8}$ in angular exposure units. Fitting just the amplitude and phase at the recovered frequency on those four samples predicts the other three impulses to within $10^{-7}$. These are numerical checks on simulated means. No physical sampling errors or finite-rate tolerance are inferred.

At exact resonance $\rho=1$ the two single excitations mix at first order. B now sees two bright lines $X\pm a j+O(j^2)$ with strengths tending to $a/2$ each. At $j=0.04$ they are 1.335108 and 1.351398. Calling either one a shift of an isolated clock misses the other.

The off-resonant fractional shifts scale as the **inverse fourth power of the range multiplier** at leading order. The resonant splitting scales as its inverse square. Both depend on orientation and source frequency. A common change of clock units cannot account for the two different fractions at B. The [earlier clock comparison](../medium/autonomous/clock/NOTE.md) instead sent range to infinity first and kept the leading change of line strengths from a source transfer. Here the interaction remains during the long wait. Neither calculation identifies a gravitational lapse or a simultaneous bend of a light signal.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.dispersion
python3 -B -W error -m "$m.clock" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source/stationary/dispersion
~~~
