# A positive shell coefficient from the observers’ magnetic readings

**The receivers can reconstruct a positive radial term from magnetic records. They have to pool records from outside the receiving patch.** An early test is decisive. The pooled reading already changes when none of the nearby faces can have received the source signal. This is a prediction about a collective survey. Only the final comparison, after the relevant records have been exchanged, is available to its participants.

[Design](DESIGN.md) · [Observer reconstruction](records.py) · [Finite counters](records.json) · [Range calculation](survey.py) · [Predictions](survey.json) · [Checks](test_dual.py) · [Truncated survey](../local/DESIGN.md)

## Which records do they share?

Keep the [cold comparison’s source](../DESIGN.md) at A. Open the balanced lower–colour pair in the two opposite real signs. The odd probability difference in isolation is $F_4$. Use the same smooth weak exposure schedule, equal weights on six orientations, inversion-symmetric companions, minimum fields and c5 reference. At B the observers compare **faces**, with no material tag. The test uses the declared regular chart and the c3 pairing of field records. No archived field measurement enters.

On each copy one observer per face records the real magnetic flux $\Phi_f$ at the chosen comparison. These fluxes commute. Keep the paired records and all outcomes. Subtract the common mean over faces and divide by $\kappa=18$. From these data alone compute

$$
 Lz=\Phi/\kappa,\qquad L=C^\top C,\qquad
 X_{fg}=z_f-z_g,\qquad
 d_{fg}^2=\operatorname{Var}(X_{fg})/V_1
$$

for adjacent faces $f,g$, with $C$ the oriented face incidence and $V_1$ the same variance on the undriven blank. A constant in $z$ drops out. On this chart $Lz$ at a face is six times its value minus its neighbours’ sum. From zero, each observer adds one ninth of the residual to the current estimate, then shares it with neighbours. The nonconstant error multipliers are $1-\lambda/9$ with $0<\lambda\le9$. Thus on a finite connected chart the iteration converges. These are operations on **saved readings**. Their rounds do not advance the field clock. The inferred $z$ is a potential reconstructed from flux records, independent of the choice of an electric gauge. Recording all magnetic values jointly with the indicated precision is an instrument assumption.

The same inference can use pair covariances. Set $p=L^+(e_f-e_g)$. Then $\operatorname{Var}(X_{fg})=p^\top\operatorname{Cov}(\Phi/\kappa)p$. If each covariance entry has error at most $e$, this contraction has error at most $e\|p\|_1^2$. The gap and blank also need nonzero lower bounds before dividing. The numerical comparisons below concern ideal means, with no shot resolution claim.

There is a finite length interpretation for this instrument. On a triangle $f,g,h$ the centred differences obey $X_{fg}+X_{gh}=X_{fh}$. Their root mean squares obey the triangle inequalities, and polarization fixes their Gram matrix. Neighbouring triangles share exactly the same edge lengths. The blank adjacent length is one face pitch. This defines a triangulated statistical geometry. It does not identify an arbitrary long baseline with the variance of an endpoint difference. A chord across $\sqrt3$ pitches gives only 1.64709 in blank squared units. The [owner interchange](../ruler.py) asks a different question. It moves a stock across an owner edge perpendicular to the two queried faces and includes a longitudinal phase.

## A finite check using only the counters

On a $12\times12$ periodic calibration use one signed source at face 0 on the edge to face 1 along the first axis. Use one balanced exposure at the opening. Compare the faces four and five pitches along that axis. The receivers need only the neighbouring addresses, source gap, blank correlations and high-minus-low correlations. The [receipt](records.json) stores one row of the translation-invariant blank and two columns $Q$ of the difference. The full simulation checks every entry of the reconstruction $Q(Q_I)^{-1}Q^\top$ for the selected column indices $I$. This rank-two compression applies to this one impulse. The inference function reads no oscillator modes or source settings beyond the measured gap.

| Lag | 1 neighbour update | 3 updates | 4 updates | 512 updates |
|---:|---:|---:|---:|---:|
| 1 | 0 | 0 | $1.58890\,10^{-6}$ | $3.68806\,10^{-4}$ |
| 9 | $-2.98099\,10^{-4}$ | $-9.55576\,10^{-4}$ | $-1.13146\,10^{-3}$ | $-2.36680\,10^{-3}$ |

Each entry divides the change by the source gap and the blank variance at that depth. At lag one the magnetic pilot is supported at the two source faces. Until the fourth update this support is absent, giving exact zero. The direct calculation returns values below $10^{-20}$ there. The [independent test](test_dual.py) checks the result against the periodic field recurrence and a direct mean-zero solve.

## One common range survey

Report the derivative of the higher-minus-lower squared lengths at zero source rate, divided by $F_4$. At each centre from 42 through 55 pitches use the three opposite pairs of single bonds to infer the symmetric tensor $h$ with reading $b^\top h b$ along unit face direction $b$. Withhold the sums and differences of nearby directions and the first and third harmonics of the face differences. For a harmonic use the change of $-\log|\langle e^{imX}\rangle|$ divided by $m^2 V_1/2$. These are comparisons of recorded flux data.

For the two late waits the [calculation below](#why-the-radial-part-survives) predicts
$$
 h(R)=\frac{H}{R}
 \begin{pmatrix}1-8/(3\pi)&0\\0&4/(3\pi)\end{pmatrix}
 +o(R^{-1}),\qquad H=\frac{4^4\pi K^2}{4c(-\log F_4)}=0.05309679
$$
in radial and tangential axes. On the finer grid the largest component error in $Rh/H$ is below $0.000052$. In units $H/R$ the opposite-averaged held changes miss by less than $0.000066$, and the finite harmonics differ from the variance result by less than $3\,10^{-9}$. The chord test concerns the **change** in nearest-edge units, irrespective of its different blank.

Apply the [same fixed-volume shell calculation](../../../../operational_coarea/rotating_rim/return_area/lapse/NOTE.md#two-volume-matches-remove-the-unknown-interior-moment) as for the owner survey. This step provisionally extends the one measured tangent to two equal tangents of a spherical three-dimensional reconstruction. In those units the shell statistic is

$$
 \mu_{ab}=\frac{\int_a^b R^2(h_{rr}+2h_{tt})\,dR
 -[R^3 h_{tt}]_a^b}{b^2-a^2}.
$$

A tangential displacement of the radial origin proportional to $1/R$ cancels between the integral and the endpoints. Here the prediction is $H(1-8/(3\pi))/2=0.00401342$. The discrete test uses the trapezoid rule on the integer radii.

| Paired field record | $h_{rr}$ at 42 | $h_{tt}$ at 42 | $\mu_{42,55}$ |
|---:|---:|---:|---:|
| 16 | $-1.8634\,10^{-14}$ | $3.9415\,10^{-11}$ | $1.24894\,10^{-9}$ |
| 80 | $-2.1480\,10^{-6}$ | $2.6883\,10^{-5}$ | $0.000808065$ |
| 334 | $0.0001911794$ | $0.0005365537$ | $0.0040146014$ |
| 392 | $0.0001911797$ | $0.0005365539$ | $0.0040145974$ |

The coarser extrapolation changes the two late shell coefficients by less than 0.008%. Record 80 precedes the long-wave front. Record 16 is earlier even than the microscopic reach at every surveyed face. Local marked returns are exactly unchanged at 16. The early shell terms come from pooling records, including source-adjacent ones.

## Why the radial part survives

For a unit face difference $b$ the electric translation generating the magnetic characteristic is $C L^+ b$. It is the minimum-norm circulation with that face curl. For $b=C^\top v$ from one seam $v$ this is precisely the transverse projection of $v$. The [retarded kernel](../../ASYMPTOTIC.md#1-reduce-the-two-local-records-to-a-causal-kernel) therefore enters here with **only** its transverse part $D+iY_T$. For separated seams the previously computed causal pilot gives $Y_T=Y-nL_{uv}/108$. The omitted longitudinal contribution to $Y$ was essential for a charged material hop. No such hop is made in this survey.

For clarity the [small simulation](records.py) uses the nonconstant normal modes of the finite calibration chart. With vacuum-normalized magnetic ports $P_j=u_j\sqrt{\lambda_j/(36\Omega_j)}$, set $P=(P_j)_j$, source displacement $\alpha=4d_u$ and $z_*=-iP(e^{-in\theta}\alpha)$. At a balanced exchange the two source exits are equally weighted, with opposite displacements. Before averaging, each conditional packet is a vacuum arm plus a displaced arm with relative factor $\pm i$, divided by $\sqrt2$. The vacuum second moment is $PP^\top$, the coherent second moment adds $4\operatorname{Re}z_*\,\operatorname{Re}z_*^\top$, and the vacuum–displaced matrix element is $F_4(PP^\top+z_*z_*^\top)$. Averaging the exits cancels the mean. High minus low leaves $2F_4\operatorname{Im}(z_*z_*^\top)$. This equals the derivative for a weak exposure because the sign-sensitive term scales as its sine. Contract with $p$ and sum the slots. Thus, with $q=4$, $V_1=-2\log F_4/q^2$ and $w_n$ the [smooth source schedule](../../ASYMPTOTIC.md#one-schedule-for-every-receiver),

$$
 \delta d^2=\frac{4q^2}{V_1}\sum_n w_n\,\langle D(n)Y_T(n)\rangle_{\rm axes}.
$$

For $e^{imX}$ replace $D Y_T$ by $\sinh(mqD)\sin(mqY_T)/(mq)^2$. This also follows by expanding the two signed displacement orders. No volume or force fit enters.

Let $N$ point from A to B, $a,b$ be the two unit dual directions, $l=(a\cdot N)(b\cdot N)$ and $p_\perp=(a\cdot N^\perp)(b\cdot N^\perp)$. In the [regulated continuum integral](../../ASYMPTOTIC.md#4-first-differences-of-the-front), put $t=cn/R$ and $f=\sqrt{1-(t+i0)^2}$. The transverse expression is

$$
 \frac{K}{R}\left[\frac{l}{f}+(p_\perp-l)(f+it)\right].
$$

For the variance, $2 D Y_T$ is the imaginary part of the square. In the late windows the weight equals one from zero through arrival. The pole contributes $\pi l^2/2$ in scaled time. Above arrival the expression is purely imaginary. Below arrival, the cross term with $it$ integrates to
$$
 2\int_0^1 t(p_\perp-l)
 \left[\frac l{\sqrt{1-t^2}}+(p_\perp-l)\sqrt{1-t^2}\right]dt
 =2l(p_\perp-l)+\tfrac23(p_\perp-l)^2.
$$
Averaging source directions removes $lp_\perp$, leaves $(b\cdot N)^2/2$ for $l^2$ and the complementary half projection for $p_\perp^2$. This gives the two coefficients above. Simply rotating the owner tensor would miss the entire sub-front integral.

The endpoint $n=0$ merits a separate estimate because one cannot use the local causal cutoff for a pooled record. Split the squared kernel into the causal square and $-2nL_{uv}D/108$ in the imaginary part. For the causal square use the [smooth-window proof](../../ASYMPTOTIC.md#3-why-a-smooth-finite-window-keeps-the-continuum-coefficient). For the extra single-frequency integral away from zero time the same Poisson estimate applies with a smooth time weight. Near zero choose a fixed sufficiently small $\delta$ with $\delta\sup|\nabla\theta|<1/2$. For $n<\delta R$ the phase gradient has magnitude at least $R/3$ for large $R$, including bounded offsets. The reciprocal disk of radius $1/R$ costs $O(1/R)$ from the $O(1/|k|)$ multiplier. On dyadic annuli of radius $s\ge1/R$, rescale by $s$ and integrate by parts twice to obtain $O(s(Rs)^{-2})$ per annulus. The scaled dispersion and multiplier derivatives are bounded there. The remaining smooth region gives $O(R^{-2})$. Hence $D=O(R^{-1})$ uniformly near the endpoint and the omitted part of the extra sum is $O(\delta^2/R)$. Letting $\delta$ tend to zero justifies the full leading term. The result is the plane limit with the covariance regulator removed first.

## What remains open

The positive coefficient belongs to a particular observer reconstruction. The shared flux records support that reconstruction without access to unobserved mode amplitudes. To identify it with the proper fixed-volume response in the Einstein argument would still require the spatial and clock calibration on the same records, including the second angular direction, and the independently normalized source coupling. The owner and face readings differ experimentally. A positive number from this survey alone supplies no choice between them.

Run from RER.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.dual
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/cold/dual
python -B -m "$m.records" --verify
python -B -m "$m.survey" --verify
python -B -m pytest -q -p no:cacheprovider -W error "$d"
~~~
