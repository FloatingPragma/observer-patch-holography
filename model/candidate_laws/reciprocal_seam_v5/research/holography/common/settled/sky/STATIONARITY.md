# Fixed-volume contraction and the Einstein implication

[Summary](README.md) · [Matched records and metric](METRIC.md) · [Plan](PLAN.md) · [Three surveys](balls.json) · [Independent receiver](report.json) · [Entropy proof](Sky.lean) · [Tensor proof](Response.lean)

## 2a · A message whose success is predicted by two angular lengths

Use the same [Level 202 World fork, observers and follow-up convention](METRIC.md) throughout. The signed contrast $r$ is measured on separate preparations from the following echo. On the AC arm launch a fair letter at A or C. Use mirror triples A–B–D and C–H–J. On each, a word $U$ contains isolated visits to the near (0) and far (1) contacts. Write $S$ for the near swap. The symmetric versus antisymmetric analyzer, with the spectator assigned plus, gives $r=\langle U0|S|U0\rangle$, where $0$ denotes the near launch. Perform $U^\dagger S U$ on an unmarked copy and then the fixed transfer. The return amplitude is $r$ on each triple, up to common phase. The triples have disjoint supports. The two letters reach D and B respectively with probability $r^2$ and no substitutions.

On a BD primary apply only the final transfer, using the recorded arm flag. This makes it a blank. The [separate angular survey](METRIC.md) prepares the polar frequencies $(1\pm r)/2$ and obtains two angular information coefficients $q$. The conditional calibration of $r$ is shared. The return and transverse trials are distinct. Thus
$$
 b=\Pr(\text{letter received per primary})=qr^2,\qquad
 A=4\pi L^2q r^2=4\pi L^2 b.
$$
The [echo calculation](../echoport/README.md) and [native pulse analysis](balls.py) agree. At $r=3/4$, recording the intervening position changes conditional success from $9/16$ to $5/16$. Omitting the BD bypass changes unconditional success at $q=1/2$ from $9/32$ to $25/64$. The area identity has these operational restrictions.

## 2a · Which entropy is stationary?

Freeze $b_0$ from the reference survey. Equal chances of a live return and the **complement** of a reference return give the outside flag with probability $T=(1+b-b_0)/2$. Each arm admits four equiprobable answers, the primary letter within its own arm and a fresh fair result after restoring the stock to A and making one sharp AC comparison. The letter is independent of success by reflection of the triples. Retain the two answers outside when only a blank is sent, and send them inside otherwise. The selector stays private.

The [receiving experiment](report.py) uses a separate home R = 1600534550. The sender compares the earlier reports. Prepare the communication path before choosing the bank, via two visits each on 550–556, 556–545, 729–550, 550–556, with suffixes as in [the registration](METRIC.md). On the successful branch, probability 0.9995831155 independent of the message, 729 holds a neutral and R is vacant. Condition on readiness before the trial. Clear C before using it, including on a missed AC letter. The [parking and transmission protocol](../skycontrol/README.md) gives explicit operations. Each bit uses a swap into R and back, parking the neutral at C during a zero. R gets six local reads with every second read empty. The five transcripts correspond to 000 or 1 followed by two bits. The controller has access to more information than R. The trial includes no timing channel or private side report at R.

At $b_0=9/32$ a second implementation uses **one live echo**. The same [finite controller](../skycontrol/README.md) uses eight contacts on 729,C,A to yield the outside flag with probabilities $23/64$ after a miss and $55/64$ after a hit. Their average at success rate $b$ is exactly $T$. Marking every visit makes both probabilities $43/64$ and erases the response. The reference value is still a detector setting.

With $h$ the binary entropy in nats, the five probabilities are $T$ and four copies of $(1-T)/4$. Use the [OPH central sector definitions](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean), including the entropy of the visible flag. Block entropies outside and inside are 0 and $\ln4$, with exterior multiplicities 4 and 1 respectively. Therefore
$$
 S=h(T)+(1-T)\ln4,\qquad
 C=T\ln4=(1-b_0)\ln2+\eta A,\qquad
 \eta=\frac{\ln2}{4\pi L^2}.
$$
It follows exactly that
$$
 S+C=\ln8-D_{\rm KL}(\operatorname{Bern}(T)\Vert\operatorname{Bern}(1/2)).
$$
At the reference $b=b_0$, **$\delta S+\eta\,\delta A=0$** for every differentiable variation preserving this reader and calibration. [Lean](Sky.lean) proves the derivative directly with the OPH entropy. The fixed offset in C counts the selected extra possibilities. Only differences track area. No inference of absolute saturation of a physical rim follows.

**Controls and scope.** A direct uncompensated flag with one exposed bit on the inside and one unresolved bit outside gives residual $h'(b)b'$. Exposing the selector of the two-bank reader gives $h'(b)b'/2$ since half the trials use the frozen bank. At the middle survey these are $-0.090890$ and $-0.045445$ nats per unit transfer. The [fixed-receiver bound](../skycontrol/fixed.md) shows that with the same edge rule and maximum reference entropy no reader of these five outcomes keeps the sum constant on an interval containing the reference. Recentring for another ball specifies another detector. This is an exact local first variation, with no claim of a global stationarity law.

## 2b · The equal-volume prediction

Put $B(\chi)=\chi-\sin\chi\cos\chi$ and recall $q=1-p$, $a=L\sqrt q$, $r=\sin\chi$ and $V=2\pi a^3 B$. Hold $L$ fixed. For the derivative with respect to $p$ at fixed $V$, $B'=2\sin^2\chi$ as a function of angle gives
$$
 4q\sin^2\chi\,\frac{d\chi}{dp}=3B,\quad
 \frac{db}{dp}=-\Phi,\quad
 \Phi=\sin^2\chi-\tfrac32\cot\chi\,B .
$$
For $0<\chi<\pi/2$, $\Phi>0$. Indeed $2\sin\chi\,\Phi$ vanishes at zero and has derivative $3\sin\chi\, B>0$. At any chosen interior reference of this family,
$$
 \left.\frac{dA}{dp}\right|_V=-4\pi L^2\Phi,\qquad
 \left.\frac{dS}{dp}\right|_{V,b=b_0}=(\ln2)\Phi.
$$
At $q=1/2,\ r=3/4$ these are $-1.21729579 L^2$ and $0.06714470$ nats per unit change. For small balls $\Phi=\chi^4/5+O(\chi^6)$. The equation at $r=1$ is only a one-sided limit of the interior survey. The statistical metric is smooth on its interior. The echo words are [dense there](directions.md), so derivatives describe the smooth continuation or convergent difference quotients with setting errors smaller than the step. Finite sampling estimates require separate error bounds. Mixing words with different radii generally gives $\mathbb E[r^2]\ne\mathbb E[r]^2$.

**Volume at fixed radial distance.** Holding a radial distance $s$ fixed within the common domain is a different experiment. Every shell of radius $z\le s$ has area $4\pi [a\sin(z/a)]^2$. For $z>0$, $\partial_a[a\sin(z/a)]=\sin(z/a)-(z/a)\cos(z/a)>0$. Increasing $p$ decreases $a$, so the volume integral to $s$ decreases strictly. This conclusion uses the same chosen metric. The equal-volume experiment alone holds its volume fixed by construction.

## 2b · What the equality implies for Einstein

Work in natural units and compare derivatives in corresponding orthonormal frames. Assume for this paragraph that the [static metric](METRIC.md) is the common spacetime. Its constant sectional curvature is $1/a^2$, so the Einstein tensor is $-3g_{\mu\nu}/a^2$. The derivative of its unit timelike contraction is $K_{nn}=3/(a^2q)$ for any unit timelike $n$. A fixed cosmological term drops out in these frames. For the static ball the [causal diamond weight](https://arxiv.org/abs/1812.01596) on the central slice is $W(u)=a(\cos u-\cos\chi)/\sin\chi$ at angular radius $u$. Direct integration gives
$$
 I=\int_0^\chi W(u)\,4\pi a^3\sin^2u\,du
   =\frac{4\pi a^4}{3}\Phi,\qquad A'|_V=-I K_{nn}.
$$
This is a finite-radius identity. As $\ell=a\chi$ tends to zero, $I\sim 4\pi\ell^4/15$ as in [OPH's small-ball theorem](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean).

For a uniform incremental normal stress $\rho=\partial_p T_{nn}$ the independent physical requirement is
$$
 S'=2\pi I\rho\quad\Longleftrightarrow\quad
 \rho=\frac{3\ln2}{8\pi^2a^4}.
$$
This is a target for a source instrument. Defining the source by this equality would make the test circular. A sufficient comparison starts from the [sharp BD action](../skystress/README.md) of slope $k=\pi/4$. Identify its proper duration $\tau$ and the support of its reference-subtracted Killing energy independently. In static coordinates $N\,dV=a^3d^3u$ for Cartesian detector means $u$. Equal incremental energy per equal Cartesian volume, with total $k/\tau$, and the central thermal normalization require
$$
 \rho\,(4\pi a^3/3)\tau=k,\qquad
 \tau\ln2=2\pi a k .
$$
They imply exactly the displayed $\rho$. The sharp action reading is available. Those two physical identifications are open. In particular, the [filtered modular comparison](../skystress/README.md) measures a phase on an extension, while the unfiltered pulse fails the regional Gibbs comparison.

If $\eta=1/(4G_N)$, equivalently $G_N\ln2=\pi L^2$, the observed stationarity and these independent identifications imply $K_{nn}=8\pi G_N\rho$. This specifies a relation of units and coupling for the selected reader. It gives no independent value of Newton's constant in physical units.

## 2b · From one normal to all components

For the homogeneous perturbation, compare the current and symmetric stress in the same local frame under the [two independent rotations](../skystress/PRESSURE.md). Invariance kills the current and shear and gives one pressure $P$. The operations realizing the turns exist. Invariance of **local mechanical readings under them** remains a hypothesis. Rotations about the observer can also move the test cell.

One further test suffices in this sector. If the same adiabatic cell of volume $v\ne0$ moves through a lapse change $dN\ne0$ at fixed $Nv$ with no unaccounted work, the two equations
$$
 N\,dv+v\,dN=0,\qquad \rho v\,dN-NP\,dv=0
$$
give $P=-\rho$. This gives $\partial_p T=-\rho\,g$ in the comparison frames. The [closed switch ledger](../skystress/BANK.md) returns what it borrows and a coupled load breaks the cancellation. But the [reversible tag test](../skystress/SORTER.md) preserves the volume accessible with the tag and changes the angular volume without the tag. Every transported trial comes from AC, while the BD source is on disjoint trials. Assignment of that energy to the same mechanically strained cell is open. Alternatively, constant density and static isotropic balance imply $N(\rho+P)=C$. Equal pressures at two distinct lapses force $C=0$. See the [work and balance lemmas](../skystress/Ward.lean).

[Response.lean](Response.lean) combines the work, symmetries and normal calibration with the [OPH ten-direction decoder](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean). If the ten timelike curvature variations differ from $3/(a^2q)$ by at most $\epsilon$, exact remaining premises imply
$$
 \max_{ij}|K_{ij}-8\pi G_N\partial_p T_{ij}|\le(17/8)\epsilon .
$$
For the static homogeneous family $\epsilon=0$ geometrically. This is an implication for a variation about the reference. A vacuum-like homogeneous source is degenerate with a change of cosmological term. It supplies no localized inverse-square prediction. A general inhomogeneous source requires the [separate OPH regional tests](../relay/CAPACITY.md), including local frame coverage and error control. The [current comparison](../flux/README.md) shows why one pulse reading need not exhaust the stress. The conditions above cannot be dropped on the strength of the observed first law.

## A direct route without the work assumption

The two arguments in [Response.lean](Response.lean) use different premises.

* `response` uses the source, time and scale calibrations to compute the normal component directly. It needs local symmetry and work for the tensor inference. It also yields the same weighted entropy derivative as the observer comparison. It does not derive those calibrations from stationarity.
* `fromRecords` uses `stationarity` directly. Take a matched detector in each of the ten OPH frames with the same $L,\eta$ and the same tensor pair. If the calibrated entropy derivative in each frame is $2\pi I_i T_{nn}$ and the independently reconstructed area derivative is $-I_i(K_{nn}-\Lambda)$, $I_i\ne0$, uniqueness of the derivative gives $K_{nn}-\Lambda=(2\pi/\eta)T_{nn}$. The OPH decoder then gives $K+\Lambda g=(2\pi/\eta)T$. This implication permits different nonzero weights in the ten frames. It assumes neither pressure isotropy nor a prior de Sitter metric. For derivatives in corresponding orthonormal frames with fixed cosmological term take $\Lambda=0$ in this residual. For finite errors see [the quantitative implication](../relay/README.md#three-comparisons-for-the-einstein-implication).

Neither argument treats one comparison as ten measured frames. A strictly traceless stress increment in fixed orthonormal frames cannot be the first route's $-\rho g$ for nonzero $\rho$. Identifying a trace or vacuum contribution and its modular weight would be necessary to use a conformal matter argument there. The [surprise variance](../skyvariance/README.md) also rules out identifying the full modular observable with one weighted BD activation. That stronger identification is unnecessary for the derivative theorem. A matched first moment and the physical survey would suffice.

## Direct finite bound for the 19-answer reader

[Fixed.lean](Fixed.lean), `fixedReaderTensor`, uses [Tangent.area_rate](Tangent.lean) and [OPH's quantitative theorem](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean). This is a separate implementation of the first variation using the fixed table on **every** matched frame. It uses neither a moving reference bank nor an assumption about the derivative of the work ledger.

For observer team $i$ let $s_i$ be its public entropy derivative and $\alpha_i$ its angular area derivative on the same intervention at fixed volume. Start each calibrated detector at the stated reference. The incoming slopes $q'_i,z'_i$ predict $-s_i/\ln2=(9/16)q'_i+(3/4)z'_i$. The theorem discharges the stationarity error exactly. Two independent comparisons remain. In the chosen units, for a common weight $I>0$ and ten calibrated timelike directions require
$$
 |s_i-2\pi I T_{nn,i}|\le e_b,\qquad
 |\alpha_i+I(K_{nn,i}-\Lambda)|\le e_a .
$$
Then entry by entry
$$
 |K+\Lambda g-(2\pi/\eta)T|_{ij}\le
 \frac{17}{8}\,\frac{e_b+\eta e_a}{\eta I}.
$$
In particular zero errors give exact equality without measuring a gravitational acceleration. Observation and calibration uncertainties enter the two errors. Local detector turns are not ten distinct timelike frames. The measured rates alone give neither bound on physical $T$ or $K$.

**Finite radius matters.** OPH writes the positive scalar coefficient as $4\pi\ell^4/15$. To use the bound with an independently justified common curved weight $I$, take its scalar parameter $\ell=(15I/(4\pi))^{1/4}$. This only evaluates the algebraic coefficient. It does not identify that parameter with a measured geodesic radius. At the middle survey in $L=1$ units the geodesic radius is 0.59967045. Its flat small-ball coefficient is 0.10833510, about 6.8% above the integrated weight 0.10144132. Substituting the physical radius into the flat formula instead requires carrying that mismatch through both error terms. No continuum convergence follows from one such radius.
