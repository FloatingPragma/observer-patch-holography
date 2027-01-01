# What does a phase record predict for two falling probes?

**[PC-003481](https://openrsi.foundation/openrsi-physics/commons/p/PC-003481/) and [PC-001069](https://openrsi.foundation/openrsi-physics/commons/p/PC-001069/) · 2a and 2b.** Keep the [two angle records](RECORDS.md) on the [same Gowdy clock crossing](GOWDY.md). The field team reads modes 3 and 4. The gravity team uses the longitudinal tidal acceleration and expansion. Without either phase of modes 5 and 6 the gravity team can recover **twice** the field angle, within $5\delta$ of a turn. One more orientation reading resolves the twofold ambiguity. Here $\delta$ is the prepared copy tolerance in the travel coordinate of the angle detector.

There are two instruments. The first takes the ordinary geometric response on an exact finite-mode family of vacuum solutions. The second takes a specified mixed response on the original field preparation with arbitrary spectator modes. The common proof starts with geometry, independently of the choice of wave packets.

## A longitudinal measurement

Use the [polarized vacuum equations and normalization](GOWDY.md#the-readings-and-the-nonlinear-constraint). Write $\tau=\log t$ and $a=(\lambda-\tau)/4$. The two directions orthogonal to the Killing circles have metric $h=e^{2a}(-dt^2+d\theta^2)$. Geodesics initially at rest in the Killing directions stay at fixed Killing coordinates by their two conserved momenta. The corresponding surfaces are totally geodesic. At each marked angle release two neighboring probes with zero relative radial velocity. In the infinitesimal separation limit let $g$ be their fractional separation acceleration on the reference probe's proper clock. With the [tidal sign convention](TIDAL.md),

$$
 g=R[h]/2=e^{-2a}(a_{tt}-a_{\theta\theta}).
$$

This follows by contraction of the two-dimensional curvature tensor or direct differentiation of the conformal metric. Use the measured longitudinal scale per coordinate angle $e^a$, its log rate $a_\tau$ relative to the areal change, and the global normalization $p$. Form the combined reading

$$
 K=2p\left(e^{2a}g+\frac{a_\tau}{t^2}\right).
$$

The expansion term is essential. The [Gowdy equations](https://link.springer.com/article/10.12942/lrr-2010-2) give $P_{\tau\tau}=t^2P_{\theta\theta}$, $\lambda_\tau=P_\tau^2+t^2P_\theta^2$ and $\lambda_\theta=2P_\tau P_\theta$. Differentiate the second in $\tau$ and the third in $\theta$. The two momentum terms cancel, giving

$$
 K=\frac{p}{2t^2}(\lambda_{\tau\tau}-t^2\lambda_{\theta\theta})
   =pP_\theta^2=(\partial_\theta\phi)^2 .
$$

This predicts a response of falling probes *together with* the measured scale and expansion. There is no assertion that the wave angle fixes the absolute acceleration by itself.

## A test without either copied phase

Write $K_r=\langle K e^{-ir\theta}\rangle$ and $Z_j=\langle\phi e^{-ij\theta}\rangle$. Choose one copy in [the angle preparation](RECORDS.md#one-comparison-on-the-scale). Its angle is $x_1=(6\arg Z_5-5\arg Z_6)/(2\pi)$ modulo one. The original $x_0$ uses 3 and 4. The support gives $d(s(x_0),s(x_1))\le\delta$, where $d$ is circular distance in turns. Since $s'\ge 2/5$ we have $d(x_0,x_1)\le 5\delta/2$.

**Ordinary geometric reading.** First take the exact classical subfamily with only modes through 6 in $\phi$ and its momentum. The linear wave equation preserves it. Reconstruct $\lambda$ with all its induced harmonics and impose the [zero total momentum condition](GOWDY.md#which-part-of-the-metric-is-kept). Neither the metric exponential nor Einstein's equations are truncated. The top two coefficients of the measured $K$ have just the following contributions,

$$
 K_{11}=-60Z_5 Z_6,\qquad K_{12}=-36 Z_6^2.
$$

For $[z]=z/|z|$, let $U=[-K_{11}],\,V=[-K_{12}]$. Then

$$
 Y=U^{12}\overline V^{11}=e^{4\pi i x_1},\qquad
 d\!\left(\frac{\arg Y}{2\pi},2x_0\right)\le5\delta .
$$

Only the neutral combination $Y$ needs to be observed. Its phases under a change of angular origin cancel exactly. For a numerical amplitude control choose radial supports $0.1\le|Z_5|\le0.101$ and $0.2\le|Z_6|\le0.202$ in the original preparation. This predicts $1.2\le|K_{11}|\le1.22412$ and $1.44\le|K_{12}|\le1.468944$. Activating mode 7 can break both predictions by contributions from pairs $(4,7)$ and $(5,7)$.

**Mixed geometric reading.** The following version removes that restriction. For a mode $j$ let $V_j$ reverse both its coordinate and its momentum. These operations preserve the vacuum solution space and the global momentum constraint. On the field they are oscillator parity operations on both members of a pair. Define a single observable by the two sign contrasts

$$
 C_r=\tfrac14(1-\mathrm{Ad}_{V_5})(1-\mathrm{Ad}_{V_6})K_r,
 \qquad \mathrm{Ad}_V K=V^\dagger K V .
$$

Keep both coordinates of the geometric pattern including its phase. In the classical calculation one can compare four preparations related by the stated sign reversals. Only the product of the two selected harmonics survives. At every regulator retaining harmonics through $L\ge6$,

$$
 C_{11}=-60Z_5 Z_6,\qquad C_1=60\overline Z_5 Z_6 .
$$

Thus $Y'=[-C_{11}]\overline{[C_1]}^{11}$ gives exactly the same doubled phase, with the same tolerance, for any spectator amplitudes. Both magnitudes are in $[1.2,1.22412]$ on the specified supports. Relative complex errors bounded by $\eta_{11},\eta_1<1$ enlarge the phase tolerance by at most $(\arcsin\eta_{11}+11\arcsin\eta_1)/(2\pi)$ turns by the tangent bound for a disk. An error $\epsilon_x$ in $x_0$ adds at most $2\epsilon_x$.

## Which orientation remains ambiguous?

Reversing both waves together preserves both response coefficients and advances $x_1$ by half a turn. The geometric comparison alone cannot distinguish these two inputs. In fact [the single-step symmetry](RECORDS.md#a-finite-certificate-and-its-limit) fixes the density in the angle coordinate to $1+\tfrac35\cos(2\pi x)$. Folding to twice the angle removes that entire first harmonic. The doubled angle is uniform. To test copying, compare it with twice the original angle on the same preparation. Its marginal distribution cannot establish the match.

If a separate detector also reads the orientation of mode 5 relative to the response, it can ask for the invariant

$$
 X=[Z_5]\overline{[C_1]}^{5}=e^{2\pi i x_1}.
$$

This does not require mode 6's phase as an input. The first-quarter fraction for $X$ must then be $1/4+3/(10\pi)$ under the earlier symmetry assumption. A uniform phase model gives $1/4$. The finite arc error bound of [the record test](RECORDS.md#a-finite-certificate-and-its-limit) applies unchanged. An alternative preparation translating the copy by half a turn leaves $Y'$ unchanged and gives $1/4-3/(10\pi)$ on this oriented test. It no longer satisfies the original copy support.

## Quantum domain and clocks

Quantize the finite family separately when using the ordinary reading. Vanishing higher *classical* modes are not a vacuum projection suppressing fluctuations of higher quantum modes. For either version quantize the densitized geometric combination as a single reduced observable. At finite mode number take symmetric ordering of the displayed quadratic metric derivatives. Evolution is linear in the canonical coordinates, so differentiating symmetrized quadratic products gives the same cancellation as classically, with the cross terms symmetrized on both sides. For nonzero Fourier coefficients all metric contributions here are determined by the constraints without choosing the homogeneous integration constant. The result is multiplication by the indicated functions of commuting field coordinates on the oscillator data space. Taking neutral combinations before restricting to the translation kernel gives physical observables. Individual charged Fourier phases require an angular reference.

For the mixed reading the cancellation is exact on the finite-mode core at **every** cutoff above 5. The remaining formula uses only two modes. This gives a well-defined observable on the full [reduced field representation](GOWDY.md#quantum-comparison-on-the-constrained-sectors), including the original preparation. It makes no claim that the unsmeared infinite sum for $K$ exists as an operator. A quantum instrument for the combined response is an assumption. Marginal histograms on four unrelated copies cannot be multiplied to reconstruct a phase-bearing single event. Neither measuring the same wave twice nor multiplying separate quantum estimates of lapse and acceleration would be a direct test of this geometric detector.

At fixed clock occupation use A's increasing zero. Use B's decreasing zero for $k=1$ and its increasing zero for $k=2$. These are the same $t=1$ crossing. The [unitary switch](GOWDY.md#quantum-comparison-on-the-constrained-sectors) carries the detector and the field projectors together. Consequently the same joint support and the same oriented arc weights hold in either description. The input for the support statement is the [impossible-record rule](RECORDS.md#what-is-assumed-about-probabilities) on this joint comparison. No separate probability assignment to every projector is needed.

Run [field.py](field.py) with Python 3.10 or later. It checks smooth classical data using the longitudinal field equations before comparing to the proposed Fourier answers, verifies both clock registrations, and retains controls omitting the expansion term, adding the seventh harmonic and translating the copied phase. This is a conditional prediction in the reduced theory. No observation of these geometric instruments on the repair law has been established.
