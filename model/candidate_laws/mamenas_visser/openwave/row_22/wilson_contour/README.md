# What does a closed colour contour record at long holding time?

A colour triplet traverses the same spatial route early in one coherent arm and late in the other. The observer compares the returning arms in two quadratures. On each of 21 registered routes on the 1-, 20-, 80- and 320-cell carriers, the measured overlap of two axial colour standards is positive. A finite transfer identity then fixes the limiting contour reading and gives **zero asymptotic log attenuation per holding visit at each tested separation**. No indefinitely long measurement is required. The longest path spans 64 graph hops. [Count inference](INFERENCE.json) · [Native rotations and complete returns](RECORDS.json) · [Earlier one-route experiment](../gauss_link/README.md)

**Scope**: Finite simulated Wilson contour for the triplet's ordinary, zero-charge real rotations with independent temporal bookings. A coherent path switch, shielded home triplet, equal spatial pulse settings, address transfer and final recombiner are supplied. The experiment compares native colour turns through this controlled apparatus. Relating its real-time attenuation to the Euclidean ground-state potential of two static charges would require a transfer-matrix identification.

## Preparation and finite implication

The probe and home reference share a normalized trace pair. The probe starts at port zero on a coherent path switch. One arm traverses the fixed connector $L$ first and waits at port $b$. The other waits at $a$ and traverses the same connector last. A coherent address router carries the data register through the same chosen geodesic on each arm. Each spatial link uses a publicly commissioned maximal native turn in globally ascending seam orientation. The two arms share these spatial settings. At either endpoint the observer supplies independent, tracial sector-zero stocks for the AA, BB and AB signs on its first internal neighbour. The two wait clocks use distinct appointments even when their physical seam coincides. Both setting tapes are drawn and stored independently of the route arm, so their readout carries no which-path signal. The waits activate the native rotation with $p=(1/3)(1-1/9)=8/27$, since each fresh sign is positive with probability $2/3$. [Source of the three signs](../DESIGN.md) · [Six-level circuit check](test_contour.py)

Let $V_j=(1-p)I+pR_j$ be the average one-appointment amplitude on end $j$. For $T$ independent visits, the complex recombiner contrast is
$$
 W(r,T)=\tfrac13\operatorname{tr}\!\left[(L V_a^T)^\dagger V_b^T L\right].
$$
Here superscript $T$ counts successive visits. Terminal frame changes $L\mapsto G_b L G_a^\dagger$ and $V_j\mapsto G_j V_j G_j^\dagger$ cancel inside the trace. Interior frame factors also cancel between successive spatial links. This comparison tests a closed fundamental contour. Its ensemble is the specified stochastic clock service. [Direct two-arm and local-frame checks](test_contour.py)

A rotation through $\gamma_j$ about the real normalized axis $n_j$ has eigenvalues $1,e^{\pm i\gamma_j}$. For the axial projector $P_j$, $\|V_j^T-P_j\|=q_j^T$, with $q_j=|1-p+p e^{i\gamma_j}|<1$. Subtracting the axial projections one at a time inside the normalized trace bounds the error by $q_a^T+q_b^T$. Therefore
$$
 W(r,\infty)=\tfrac13|\langle n_b,L n_a\rangle|^2.
$$
One calibration copy sent along $L$ with input axial at $a$ and a yes/complement axial detector at $b$ measures precisely the squared overlap on the right. Positive overlap guarantees an eventually positive real $W$ and $-\lim_{T\to\infty}\log[W(r,T+1)/W(r,T)]=0$. The corresponding double ratio for two registered distances tends to one. This holds also when the finite-time contour is small. No numerical logarithm of a zero count is taken. [Acquisition](measure.py) · [Independent count reduction](read_contour.py)

## Records, controls and choices

Two independently seeded simulated stations keep all four controls and the yes/complement arms, including small or vanishing quadratures. There are 67,108,864 copies per setting. A simultaneous 99% Hoeffding interval covers 1,058 primitive probabilities. The smallest axial lower bound is 0.00150366, giving a limiting contrast above 0.00050122 on every tested route. All terminal contractions are below 0.922. The exact smallest plateau is 0.00060253 at 14 hops on the 20-cell board. At 64 hops on the 320-cell board it is 0.03721495. Counts at 512 visits agree with the separately read axial plateaus. A purely real rotation word has zero imaginary quadrature. A supplied single centre phase gives $(X,Y)=(-1/2,\sqrt3/2)$ at zero wait and deliberate arm dephasing gives $(0,0)$. [Complete outcome banks](RECORDS.json)

For a changed field, independently supply a centre phase for every spatial hop and holding visit on one arm. Sample $1,e^{2\pi i/3},e^{-2\pi i/3}$ with probabilities $2/3,1/6,1/6$, giving mean $1/2$. The new contour is $2^{-rT}W(r,T)$ and its asymptotic log debit is exactly $r\log 2$ per visit. The one- and two-hop measurements at one and two visits resolve the slope with the same path detector. This control was chosen to give an area term. Admitting it into the native run would insert the property under test. Ordinary turns, the tracial sign stocks and registered spatial stops reuse the earlier colour experiment. The axial detector and coherent routing were chosen after the earlier single-route null was known. The source rotations, energy units and gauge action of any emergent confining field would require a separate connection. [Changed-law result](INFERENCE.json) · [Full confinement criterion](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L126)

The count headline runs using the standard library. Run it with the area-fluctuating arm to challenge the plateau gate. The unchanged checker then exits with code 1.

~~~sh
python -B model/candidate_laws/mamenas_visser/openwave/row_22/wilson_contour/read_contour.py
python -B model/candidate_laws/mamenas_visser/openwave/row_22/wilson_contour/read_contour.py --mutate
OPENBLAS_NUM_THREADS=1 python -B -m model.candidate_laws.mamenas_visser.openwave.row_22.wilson_contour.measure
~~~
