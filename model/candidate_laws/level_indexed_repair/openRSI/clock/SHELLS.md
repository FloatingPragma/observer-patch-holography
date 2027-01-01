# Two clocks agree and a third can detect a superposition

**[PC-002701](https://openrsi.foundation/openrsi-physics/commons/p/PC-002701/) · 1 January 2027 · 2a and 2b.** Here is a construction for two gravitating bodies that separate and recombine. In two alternative experiments the moving body ages by exactly the same amount. So does a laboratory outside it. An inner observer accumulates **different** proper times. Three correlations between a clock and the control of the motion then distinguish a coherent preparation from the mixture, even with an unknown phase on that control.

The classical solutions include the motions, junction stresses and binding energy in spherical general relativity. The quantum calculation uses two controlled semiclassical histories and a test clock. This is a proposed answer in that sector. The coherent drive, probe coupling and quantum operations are assumptions. The [repair comparison](README.md) establishes an event matching procedure on different records. It does not establish these assumptions.

## What is compared

Let A be a clock fixed on an inner spherical shell. B is the outer shell with a coherent binary control S. D is a laboratory at a larger fixed area. The two shells start and end at rest in the same places. Before the excursion B sends one timing signal inward and one outward. It repeats this after reunion. A and D compare the intervals between the respective arrivals. B uses its own elapsed proper time. Use the same angular material markers at emission and reception. Only the radial geometry enters.

Use the surface areas of the two material bodies to identify their radii. They are different relative arrangements when one history holds B near A while the other holds B farther away. For instance, the curvature just outside B at that hold is different. No change of coordinates acting on both matter and geometry identifies the two histories while preserving the marked operations.

Here is the prescription more generally. Label alternatives by physical preparations. Solve the classical equations with each complete source including the drive. Specify preparation and readout at intersections of material worldlines and signals. Use the propagator of the probe between these events in each solution, with a common identification of the input and output ports by the apparatus. Carry the alternative as a coherent control until recombination. A diagonal geometry reading acts with the classical values on the two alternatives. A cross term requires the relative phase and overlap of **all** remaining records, including the drive. Neither two separate classical solutions nor an average metric fixes that term. Below we give the actual controlled propagator and an observable insensitive to the unknown common source fringe angle.

## A pair of solutions with the same exterior

Put $c=\hbar=1$. Write $m,M$ for masses in length units, with $0<m<M$. Use a regular flat centre, then the mass $m$ vacuum region between A and B, then mass $M$ outside. Write
$$
 f_j(r)=1-2j/r,\qquad ds^2=-f_j\,dt_j^2+dr^2/f_j+r^2d\Omega^2 .
$$
Each $t_j$ is just a convenient coordinate **within that region**. The inner shell stays at $a>2m$. The outer one has radius $R(b)>\max(a,2M)$ on its proper clock $b$. The outside laboratory has radius $D>\max R$. Along B, using future orientation and outward normals toward increasing radius, define
$$
 \beta_j=\sqrt{f_j(R)+\dot R^2},\qquad
 \dot t_j=\beta_j/f_j(R),\qquad j=m,M .
$$
Dots refer to $b$. These two maps follow from unit timelike speed. Their offsets are arbitrary. At A and D, stationary clock rates in the adjacent vacuum charts are $\sqrt{f_m(a)}$ and $\sqrt{f_M(D)}$.

The angular and proper-time eigenvalues of the extrinsic curvature on either side of B are $\beta_j/R$ and $(\ddot R+j/R^2)/\beta_j$. The [thin shell junction equations](https://arxiv.org/abs/1211.0605) give the required surface density and pressure
$$
 4\pi G\sigma=(\beta_m-\beta_M)/R,\qquad
 \frac p\sigma=\frac14\left(\frac{1+\dot R^2+2R\ddot R}{\beta_m\beta_M}-1\right).
$$
Indeed $8\pi G p$ is the outer minus inner jump of the sum of the two eigenvalues. Differentiation gives $d(4\pi R^2\sigma)/db=-p\,d(4\pi R^2)/db$, including the turns by continuity. A has the same formulas with masses $0,m$ and no motion. This accounts for the matter that holds the bodies up. Their local rest energies need not be constant. The exterior mass is exactly fixed and there are no spherical gravitational waves. We prescribe active stress control in exact spherical symmetry. We make no claim of stability of a freely moving fluid shell.

Each history is thus a classical metric with its own conserved surface sources, including during the return. Projection on one control value before mixing recovers that solution. In the reduced two-history description any scalar reading $C$ at a marked event acts as $\sum_s C_s |s\rangle\langle s|$. A readout diagonal in S alone cannot tell coherence from a mixture. The metric constrained by a given source is counted once. Tracing out a second independent label of the same solution would spuriously erase interference.

## Match B and D first

Pick three radii $r_i$ with
$$
 x_i=\sqrt{f_M(r_i)},\qquad 0<x_1<x_2<x_3<1,\qquad x_2=(x_1+x_3)/2 .
$$
Both programs traverse $1,2,3,2,1$ with identical profiles on B's clock for each leg. Give them the following **extra waits on B** at the first visit to each radius, with a positive parameter $H$.

| S | First | Middle | Last |
|---|---:|---:|---:|
| 0 | $Hx_1/2$ | 0 | $Hx_3/2$ |
| 1 | 0 | $Hx_2$ | 0 |

The B totals coincide. During a wait of length $w$ in B's book, the increment of $t_M$ is $w/x_i$. These totals are both $H$, so the two worldlines return to the *same exterior event* with identical velocities. All transit integrals cancel between histories. No transfer of a time origin between A and B is needed.

For the two outward signals the travel increments $\int_{r_1}^D dr/f_M$ are identical. The same holds for the inward pair with $\int_a^{r_1}dr/f_m$. Send the first pair sufficiently early and the second sufficiently late in the common static parts. The common waits drop out of the contrast. D's elapsed time consequently agrees exactly. For A, write $\lambda=m/M$ and
$$
 F(x)=\frac{x}{\sqrt{1-\lambda+\lambda x^2}},\qquad
 L_1-L_0=H\sqrt{f_m(a)}
 \left[F(x_2)-\frac{F(x_1)+F(x_3)}2\right],
$$
where $L_s$ is A's elapsed time between the two arrivals. This follows by integrating $\dot t_m$ along B, including the same ramps. Since
$$
 F''(x)=-3\lambda(1-\lambda)x(1-\lambda+\lambda x^2)^{-5/2}<0 ,
$$
**A always gains time in program 1.** This is a finite separation of clock predictions. An affine conversion from the two totals to A, even with an arbitrary offset, fails. The contrast vanishes with a massless interior or a vanishing outer mass difference. With just two distinct fixed wait radii and the same transits, matching B and D forces both waits equal by a nonsingular two by two system. Three is the minimum for this design.

Reparametrize either solution, including the shell trajectory, light rays and clock coupling. The emission and reception intersections and line elements are unchanged. The intermediate coordinate offsets cancel within each pair of arrivals. One can reconstruct the mass parameters from the radius and $g^{ab}\partial_a r\partial_b r=1-2j/r$ in each vacuum gap. No identification of intermediate coordinate points between histories enters. A basis rephasing of the control must also rotate the analyser. The norm of the pair of fringes below is invariant under this rotation.

## Read coherence without fitting a source phase

Prepare S in an equal superposition and use the same weights for the dephased control. Treat S as a coherently distributed instruction on B, installed before the start. Each actuator follows its local waits and the common leg profiles. At reunion reverse the copying of the instruction into local memories and bring the control to a common analyser. The required isometry on the two prepared inputs returns the radial packet, actuators and timing memories to a common output, retaining the orthogonal bit S and allowing a phase $\theta_s$ on each input. Mixing S in either equatorial basis then erases the alternative. There is time to collect the controls after the motion. Equal endpoint ages permit this boundary condition but do not prove that a given actuator realizes it. Any uncollected record matters.

At A put a clock qubit C with local Hamiltonian $\omega|1\rangle\langle1|$. The first signal prepares $|+\rangle$. The second supplies the measurement phase from B in the common stationary geometry. Use a fixed phase relative to B's first pulse, calibrated on program 0. Rotating the analyser with a second identical clock at A would subtract the signal. A measures C and later compares this answer with the control measurement. The clock has no access to the instruction during the motion.

Assume standard quantum mechanics and minimal proper-time coupling in the test approximation, as in the [clock channel](RADAR.md). Take $G\to0$ at fixed $m,M$, radii, gap, probe energies and finite duration. Scale the material masses as $1/G$, including the required stresses. Regularized test pulses and laboratories have bounded stress, hence vanishing gravitational effect. Take controls that do not respond to the clock label. Keep all probe-dependent phases from this coupling and allow arbitrary probe-independent source phases. These are hypotheses on the dynamics. A non-gravitational label-dependent actuator phase could imitate the effect. Measure actual elapsed times in separate localized calibration runs.

The resulting map in the input and output frames before the phase correction is
$$
 |s,c\rangle\longmapsto e^{i\theta_s-i c\omega L_s}|s,c\rangle|e_s\rangle .
$$
Here $e_s$ allows a residual tag independent of $c$. This map also specifies joint probabilities by projecting the two qubits in the requested bases and summing over the tag. In particular the ratio of products of the diagonal amplitudes $U_{11}U_{00}/(U_{10}U_{01})$ with the tags stripped off is $\exp[-i\omega(L_1-L_0)]$. Separate rephasings of either subsystem cancel. Choose $\omega(L_1-L_0)=\pi$ using the geometry before the coherent test. With perfect erasure the corrected output is
$$
 (|0,+\rangle+e^{i\theta}|1,-\rangle)/\sqrt{2}.
$$
Read three Pauli products on fresh runs with settings chosen independently. Define
$$
 W=\langle Z_S X_C\rangle+
 \sqrt{\langle X_S Z_C\rangle^2+\langle Y_S Z_C\rangle^2}.
$$
For a product preparation at readout, the second term is the transverse length of S times the absolute longitudinal component of C. Cauchy–Schwarz and the Bloch ball bound their sum with the first term by one. Convexity extends this to every separable output. This witness assumes calibrated qubit measurements. It is not a device-independent test.

With a repeatable unknown $\theta$, tag overlap magnitude $g=|\langle e_0|e_1\rangle|$ and phase difference $\pi+\epsilon$, direct projection gives
$$
 W=\cos^2(\epsilon/2)+g|\cos(\epsilon/2)|.
$$
At the design point the ideal coherent value is **2**. The dephased input gives **1** and orthogonal tags give the same answer. Equal paths give **0** with the program 0 correction. A varying source phase reduces the observed transverse length. If each of the three measured correlations has absolute error at most $\eta$ on a joint confidence event, subtract $(1+\sqrt2)\eta$ from the observed $W$ to obtain a lower bound. For example $|\epsilon|\le0.2$ and $g\ge0.7$ give $W>1.68$ before measurement error. A calibration error in the common clock axis must be included in the error budget too. Separate incoherent clock histograms alone would miss the distinction.

## Numbers one can replay

Set $m=1,M=2,a=5,D=32,H=10000$ and $x_i=0.7,0.8,0.9$. On each leg of duration 120 in B's book use the fractional distance $10y^3-15y^4+6y^5$ at fraction $y$ of the duration. Both velocity and acceleration vanish at each end. The endpoints lie below 22 with leg lengths below 10. The second derivative in $y$ has magnitude at most 6. Since $\beta_m\beta_M\ge0.49+\dot R^2$ and $\beta_m\beta_M\le1+\dot R^2$,
$$
 |p|/\sigma\le (0.51+44\cdot60/120^2)/(4\cdot0.49)<0.36 .
$$
The inner static shell also satisfies $|p|<\sigma$. Neither source needs negative density. Excluding common buffers, B counts 8480 on each program. The difference at A is 38.138026420, so the design gap is approximately 0.0823742849 in inverse time units. [Replay](shells.py) with `python3 -IBS shells.py` checks the rational matching equations, independently integrates the four moving segments, compares the junction expressions and projects the two-qubit output including the controls.

Earlier work treats [clocks in quantum reference frames](https://arxiv.org/abs/2112.11473) and [inequivalent shell configurations with a common exterior](https://arxiv.org/abs/2306.10984). [Qian's prior Commons calculation](https://github.com/OpenRSI-Foundation/physics-commons/issues/3189) treats a weak-field holding phase. Here finite motions, conserved stresses and three clock comparisons enter the construction. The equal-clock control tests a specific gravitational coupling, without determining the microscopic origin of a clock or gravity. General sources with radiation, uncontrolled recoil or different clock couplings require more dynamics. See also the [causality analysis of gravitational superpositions](https://arxiv.org/abs/1807.07015).
