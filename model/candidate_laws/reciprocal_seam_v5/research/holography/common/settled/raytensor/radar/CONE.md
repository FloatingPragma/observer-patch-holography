# A stationary reinterpretation of the same clock has the wrong sign

**2b · Exclusion.** Assign the shared-pair renewal to the proper arrival lapse of a receiver on a fixed-area light cone. Assign the transverse angular signal to the received area per emitted solid angle. Under this assignment the predicted mean cone shift for the sharp signal is **negative throughout the interior**. The positive calibrated stress continuation requires the opposite sign. The exclusion concerns a stationary optical assignment. The [two-launch prediction](COMMUTATOR.md) tests a different measurement involving free receivers at distinct events.

## The two assignments

Use the [same native rest settings and sign banks](COMMUTATOR.md#two-independent-count-channels-for-the-forecast) in the [simulated v5 follow-up](../coincidence/marks.json). Set $s=\sqrt{1-r^2}$ and denote the angular and clock estimates of opening probability by $Q_i^A,Q_i^C$, with $Q_0^C$ the clock estimate at the origin. The [shared-pair protocol](../coincidence/reader.py) gives a terminal disagreement probability $s\sqrt{Q_i^C/2}$. It equals the renewal rate per pair in the proposed instrument. Suppose the observable pencil area and squared lapse at fixed bearing are
$$
 A_i=2 r^2 Q_i^A,\qquad N_i^2=s^2 Q_i^C/Q_0^C.
$$
This normalizes the clock to the **same signed intervention** at the centre. Assume the receivers keep their pencil areas fixed during repeated emissions, with zero mean area drift. The [cone identity](../cone/CONSTRAINT.md) compares
$$
 H(r)=\frac{\partial_\epsilon\overline{N_i^2+A_i}}{2r^2}
$$
at zero drive. This test presupposes light-cone matching and proper area. A coincident setting on a through-origin spatial survey need not be an event on the outgoing null cone.

## Exact sign

For the sharp ray and the calibrated reference, both initial opening probabilities are $1/2$. Their derivatives agree. Write $h_0=\alpha/42>0$, $\alpha=1/(3\pi)$. The angular profile $h_i=s h_0[1-6 r^2(u\cdot e_i)^2]$ has mean $\bar h=s h_0(1-2r^2)$. The three axes integrate this even quadratic exactly. This assignment is the $\lambda=1/2$ case of the [scalar lapse family](../cone/README.md#a-test-independent-of-the-absolute-coupling). Hence
$$
 H_{\rm assigned}=\bar h+\frac{s^2}{r^2}(\bar h-h_0)
 =-h_0\,\frac{s(1+2s)}{1+s}.
$$
It tends to $-3h_0/2$ at the tip. In contrast, the [specified continuation](../cone/CONSTRAINT.md#the-specified-source) with $E=|b|=1$ predicts
$$
 H_{\rm required}=\frac{\alpha}{7}\left[(1+r^2)-(1-r^2)/3\right]
 =4h_0(1+2r^2).
$$
The tip requirement alone follows from the [local Ricci test](../matter/POLE.md) under the calibrated source response. At finite radius the full continuation is essential. A common positive gain cannot reverse the sign.

## Direct finite check at four fifths

**2a · Count result.** [The reader](commutator.py) computes each squared lapse ratio separately for the two signs using the recorded centre on its own side. Three directional estimates are averaged. At $r=4/5$, $\epsilon=1/36$, the [actual secant](commutator.json) is
$$
 \frac{\overline{(N_+^2+A_+)-(N_-^2+A_-)}}{4\epsilon r^2}
 =-.00208415445\ \pm .000000537 .
$$
The ideal assigned derivative is $-33 h_0/40$ and the required derivative is $+.02303957$. The uncertainty propagates the [count intervals](../coincidence/forecast.py) through the ratios. It contains no proper-time error model. For the stated reader the conversion from finite secant to derivative is small. Write $Q_{i,\pm}=1/2\pm\epsilon\hat h_i$ for the population readings. Then the finite clock term replaces $\bar h-h_0$ by
$(\overline{\hat h}-\hat h_0)/(1-4\epsilon^2\hat h_0^2)$.
The [common reference and confirmation correction](COMMUTATOR.md#two-independent-count-channels-for-the-forecast) is below 12 parts per million per input. At these four points $|h_i|<.003$, so the total correction is below $10^{-7}$. The profile gives an even first variation. Three axial readings need not integrate a general perturbed sky, and the finite nonlinear average here refers to the three measured axes.

The first derivative mismatch excludes a smooth identification through zero drive under the stated assumptions. A single finite sign pair alone gives no derivative bound for an unknown physical evolution. A moving receiver needs the measured correction $-\partial_u\delta\bar A/(2r^3)$ to $H$. Changing the pairing of emitted and received pulses also changes the measurement. The mark totals identify neither quantity.
