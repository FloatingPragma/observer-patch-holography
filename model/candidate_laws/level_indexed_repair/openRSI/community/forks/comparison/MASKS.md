# Which report can the neighbours discard?

**2a and 2b · A stationarity test at observer 33.** Before each cleared entrance at 56, observer 33 names its last door $J$. Each of 96, 38 and 0 answers one question. Did its last issue go to 33? Let $Y$ be the set that answered yes. The neighbours can pass a message $Z$ about $Y$. Score how much uncertainty about $J$ remains, in nats, by $H(J\mid Z)$.

On the [source at 58](../source/README.md) five new purchases on the same release and eight selections of the earlier records give a family of comparisons with variable work shape. We specify the pooling weights. At one interior reference **876 of the 877 deterministic ways of grouping the seven possible answers fail** on one change that leaves volume and area fixed. The grouping that passes retains all seven. The gain set by fixing the 96 branch works also when fixing 38 or 0. More generally, **even a noisy finite message must let the receiver recover the seven answers** to pass throughout an open region of branch responses, allowing a new gain at each reference.

The first variation itself is simpler to measure. At fixed volume each of the three neighbours can count yes answers on its own. Their summed frequency times $-\ln(3/2)$ predicts the entropy change. We give a geometric area integral with an exact common gain and exhibit the correction needed to convert it to surface area. These are comparisons in the [work chart](../PRICE.md), with no proper-area or gravitational calibration inferred.

[Replay](masks.py) · [Signed purchase suffixes](masks.gz) · [Source books](../source/work.gz) · [Core books](../doors.gz)

## 1. Three questions at a cut

Use the [registered source comparison](../source/README.md#the-source-comparison) on level-indexed repair v0.1, Level 2, seed 1492, both receipt priorities and both independent traversals. The final law has not been found. The opening deposit is 14,000,000 extra units at 58. After 4,096 entrances at 56 examine the next 284,397 cleared cuts, weighting each by the intervening net expenditure on 58's book. Match payments by ordinal. The window represents 13,298,592 source units. All selections below use the same registered cuts. They describe retrospective comparisons and require no independent random draws or common clock.

Number the three branches at 33 in its door order $96,38,0$. Under the [uniform legal list census](../THEOREM.md), a single branch considered on its own points back with probability $r_i$, its closed response in turns per turn at 33. The only restriction in joining these branch lists with 33's report is $J\notin Y$. Write
$$
 x_i=\frac{r_i}{1-r_i},\qquad e_1=\sum_i x_i,\qquad e_2=\sum_{i<j}x_ix_j,
 \qquad D=3+2e_1+e_2,\qquad x_Y=\prod_{i\in Y}x_i .
$$
Counting before imposing that restriction gives the probabilities
$$
 \Pr(J=j,Y)=\frac{x_Y}{D}\quad(j\notin Y).                                      \tag{1}
$$
Indeed every valid pair has unnormalized mass $x_Y\prod_i(1-r_i)$, and each $Y$ has $3-|Y|$ possible doors. All seven proper subsets occur. Even the complete exterior list leaves precisely these doors equally likely. The replay checks (1) and conditional uniformity given the neighbours' full numbered reports. More detailed histories could supply other information.

## 2. Eight selections and the independent work purchases

Choose any subset $k$ of three leaf observers. Keep only cuts where each chosen leaf last used a collector door. They are the following leaves, listed by the branch they belong to.

| Branch | Leaf | Parent | $r_i$ with no selection on this leaf | $r_i$ on selection |
|---|---|---|---|---|
| 96 | 1 | 64 | $55/141$ | $7/18$ |
| 38 | 37 | 38 | $987/2200$ | $329/843$ |
| 0 | 7 | 0 | $3/8$ | $1/3$ |

Each chosen leaf then has exactly two completions regardless of the other workers. Forgetting it projects uniform counting to the reduced tree with the parent's empty door collecting. This argument applies to the measured thirteen-worker marginal of the seventeen-worker census, since all leaf tests and scored readings are on those thirteen. In mask order 0 to 7, bits $1,2,4$ for the rows above, the selected net totals are 13,298,592 · 10,192,896 · 10,524,546 · 8,066,520 · 10,206,594 · 7,822,872 · 8,071,704 · 6,186,456. The selections overlap.

On separate copies of the settled release, keep all seventeen homes active. Buy the following additional units in order $(33,96,38,0,64)$ and clear.
$$
\begin{pmatrix}
873&225&1300&140&175\\
876&224&1299&139&175\\
865&246&1300&140&172\\
870&225&1300&148&175\\
873&216&1300&140&230
\end{pmatrix}
$$
All five purchases close in full turns everywhere. One unit less at 33 on the first purchase leaves two extra doors modulo three at both 33 and 0. The replay checks each signed balance and numbered issue against the settled hand, the matching receipts and the control.

For selection $k$ put the chosen leaves outside the work region. Count each payment entering from them as extra funding at its parent. Each selected edge is now an outlet from the region, with every return counted in the measured input. Thus inside, the new turn counts solve the balance equations of exactly the reduced tree. The five effective input vectors are independent for each of the eight regions. Solve for the work response between the five buyers and keep the four-by-four panel on 33 and its neighbours. Write it as $W$, with centre index $c$ and branch indices $i,j$. The measurements give the table above through $r_i=W_{ci}/W_{cc}$ and verify
$$
 B=3-\sum r_i,\qquad W_{cc}=1/B,\quad W_{ci}=r_i/B,\quad W_{ij}=r_i\delta_{ij}+r_i r_j/B .
$$
Put $G_{ij}=W_{cc}-W_{ci}-W_{cj}+W_{ij}$. For each selection all seven principal minors agree with the corresponding joint contact frequencies, as in the [registered contact comparison](../source/README.md#from-work-to-the-two-surveys). A contact is marked if either end last paid the other. Its set is $Y\cup\{J\}$.

### What is varied

For any $r$ in the open box of the table, let $t_i$ be its fractional progress from the unselected response to the selected one. Denote the responses in selection $k$ by $r^{(k)}$. Pool the eight **normalized** joint tables and the eight **response matrices** with the same weights
$$
 w_k=\frac{B(r^{(k)})}{B(r)}\prod_{i\in k}t_i\prod_{i\notin k}(1-t_i).
$$
Use the entropy of the pooled table and geometry of the pooled response. The weights sum to one and reproduce (1) and $W$ exactly at $r$. Indeed multiplication by $B$ makes each entry affine in each $r_i$ separately. In (1) use $D\prod_i(1-r_i)=B$. In $BW_{ii}$ the squares cancel. Product interpolation proves the assertion. This is an experimental choice of report and work comparison. It constructs two-sided variations from measured tables. It makes no claim that a solitary unselected release changes its own weights or dynamically realizes the pooled response.

## 3. The common first variation

Write $Q$ for the sum of the three principal minors of order two of $G$ and $V=\det G$. The [contact identity](../../loop/PATHS.md#path-counts-including-mixed-minors) or direct substitution into the formula for $G$ gives
$$
 Q=\frac{2e_1+3e_2}D,\qquad V=\frac{e_2}D,\qquad
 T=\sum_i\Pr(i\in Y)=Q-V=\operatorname{tr}G-1.                    \tag{2}
$$
In fact there are $1+|Y|$ contacts. The pair count exceeds $|Y|$ by exactly the indicator of a triple. Each single contact contributes $G_{ii}$ in expectation. Work volume is $4\pi\sqrt V/3$.

Put $L=\ln(3/2)$. On (1) the [conditional contact inequality](../../../../experiments/tidal_shape/reply_area/four/turns/ENTROPY.md) is saturated. The open choices number $3-|Y|$. Averaging their logarithm gives
$$
 H(J\mid Y)=\ln3-LQ+V\ln(9/8)=\ln3-LT+V\ln(3/4).                \tag{3}
$$
The right side is also an upper bound for any legal distribution using its observed $T,V$ with $V=\Pr(|Y|=2)$. Thus, while the **scored** report may require all seven answers, the **source differential** at fixed volume needs only three separate marginal counts,
$$
 \dot H(J\mid Y)=-L\sum_i\frac{d}{dt}\Pr(i\in Y).
$$
This is a finite first variation of conditional Shannon entropy. Indeed for any distribution $p$ on the twelve legal answers define
$$
 K(j,Y)=-\ln P_*(j\mid Y)=\ln(3-|Y|).
$$
At the census reference $P_*$ all legal pairs are positive. The exact gap $E_p K-H_p(J\mid Y)$ is the mean relative entropy of the conditional laws from those of $P_*$. Consequently the differential of $H$ equals that of $E_p K$ on **every** normalized two-sided variation there, even one leaving the census family. Applying the geometric inference to such a variation still requires agreement of its contact counts with work. No identification of this score with a stress tensor is used.

For the ellipsoid surface $A(Q,V)$ of [SURFACE](../../../../experiments/tidal_shape/reply_area/three/SURFACE.md), $A_Q>0$ and $A_{QQ}<0$. At each reference $(Q_*,V)$ the fixed-volume ceiling obtained from (3) and the area tangent gives the common gain
$$
 \eta_*=L/A_Q(Q_*,V).
$$
Then $H+\eta_* A\le H_*+\eta_* A_*$ with equality at the reference. This supplies the hypotheses of [saturated_ceiling_on_fixed_volume_path](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L37-L52) on this measured family. The same gain works on every fixed-volume direction at that reference.

For a concrete check use
$$
 r_*=(30/77,3/7,4/11),\quad x_*=(30/47,3/4,4/7),\quad
 Q_*=509/539,\quad V_*=837/5390.
$$
The work area is 6.9990621254 and $\eta_*=0.1444531423$, rounded down within $10^{-10}$. Hold the odds in one branch fixed and increase $e_1$ at unit rate. Keep $V$ fixed by setting $e_2=V(3+2e_1)/(1-V)$. The other two odds solve a quadratic with distinct positive roots at the reference, so a two-sided local path exists in each case. Holding 96, 38 or 0 separately gives
$$
 \dot Q=3\dot D/D^2=26508/250415>0.
$$
Thus the gain determined by one variation transfers to the other two. The replay verifies the distinct tangents. This tests the common-direction criterion of [ordinary_calibration](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L85-L98). These are analytic variations of the supplied pooling protocol.

## 4. One comparison rejects 876 compressions

Hold both $e_1$ and $e_2$ fixed. These fix $Q,V$ and hence ellipsoid area, even though the labelled work matrix may change. Vary the odds on the circle with fixed sum and squared norm. A tangent, also used as a differential operator, is
$$
 \mathcal L=(x_2-x_3)\partial_1+(x_3-x_1)\partial_2+(x_1-x_2)\partial_3 .
$$
The reference is interior and the tangent nonzero. Any entropy trading solely against area at fixed volume must have zero derivative on it for every gain.

A deterministic message $Z=f(Y)$ specifies a partition of the seven sets. There are 877 up to message labelling. Put $p_{jY}=\Pr(j,Y)$, $p_z=\Pr(Z=z)$ and $p_{jz}=\Pr(j,Z=z)$. On this circle
$$
 \dot p_{jY}=p_{jY}\sum_{i\in Y}\dot x_i/x_i,\qquad
 \dot H(J\mid Z)=\sum_{j,Y}\dot p_{jY}\ln(p_{f(Y)}/p_{j,f(Y)}).
$$
Every argument of a log and every coefficient is rational at the reference. If this derivative vanishes, clearing coefficient denominators and exponentiating forces the signed exponent of every prime in the product to be zero. The replay enumerates the partitions by adjoining each answer to any existing class or opening one new class. At $r_*$ the exponent of two rejects 873 partitions, and that of three rejects three more. The only survivor keeps all seven answers. Its derivative vanishes by (3). At the unselected response the analogous formal test rejects 871 and five respectively. That point lies at a corner of this box, so the two-sided operational test here is at $r_*$.

## 5. Even a finite noisy report must recover the answers

Let $K(z\mid Y)$ be any fixed stochastic channel with finitely many outputs, independent of $J$ conditional on $Y$. Suppose $H(J\mid Z)$ has zero derivative along the above circles throughout any nonempty open set of positive odds. This is necessary for a local area gain at every reference there, even allowing the gain to vary. Then each possible $z$ identifies a unique $Y$.

For the proof put
$$
 q_{zj}=\sum_{Y:j\notin Y} K(z\mid Y)x_Y,\qquad g_z=\sum_j q_{zj}.
$$
Omit zero polynomials. Each is affine in each variable separately, of total degree at most two, with nonnegative coefficients. Each $q_{zj}$ omits variable $x_j$. Since $\mathcal L D=0$, the entropy condition is
$$
 0=\sum_z (\mathcal L g_z)\ln g_z-\sum_{z,j}(\mathcal L q_{zj})\ln q_{zj}.       \tag{4}
$$

Fix a coordinate $x_i$. Group the polynomials depending on it by their common root in $x_i$, viewed as a rational function of the other two variables. In each group let $R$ be the sum of the $g$ terms minus the sum of the $q$ terms, preserving multiplicities. Then **$\mathcal L R=0$**. Indeed for generic fixed positive values of the other variables in the open patch the distinct root functions are distinct numbers. Near that slice each log depending on $x_i$ is a constant plus $\ln(x_i-\rho)$ for its root $\rho\le0$. Differentiate (4) three times in $x_i$. The result is a rational identity since the coefficients have degree at most two. At a root $\rho$, writing $\mathcal L R=a+b(x_i-\rho)+c(x_i-\rho)^2$, the pole is
$$
 \frac{2a}{(x_i-\rho)^3}-\frac b{(x_i-\rho)^2}+\frac{2c}{x_i-\rho}.
$$
All three coefficients vanish, since other groups have no pole there. Polynomial identity extends the result from generic slices.

The only separately affine polynomials of degree at most two killed by $\mathcal L$ are $A+B e_1+C e_2$. This follows by equating the linear and pure square coefficients. If the group contains a $q_{zj}$, its root $\rho$ is independent of $x_j$, where $j\ne i$. At $x_i=\rho$ every group member vanishes. Write $t$ for the third variable. Equating the constant and linear coefficients in $x_j$ gives
$$
 A+B(t+\rho)+Ct\rho=0,\qquad B+C(t+\rho)=0.
$$
If $C\ne0$, substitution gives a nonzero quadratic coefficient $-C$ in $t$, impossible. Hence $C=B=A=0$. Thus in every group containing a $q$ the two sums agree as polynomials.

Sum just those group identities. On the right are all $q$ depending on $x_i$. Their $x_i$ coefficients already give the $x_i$ coefficients of **all** $g$ depending on $x_i$. By positivity none of those $g$ can be absent from the left. So the summed identity includes them all. Each is a sum of its own $q$ terms. Positivity now forces every nonzero $q$ under each such $g$ to depend on $x_i$. In particular $q_{zi}=0$ there, since it omits that very coordinate. Thus if one possible set at output $z$ contains $i$, every possible set there contains $i$. Apply this to the three coordinates to recover $Y$.

Conversely recovery gives $H(J\mid Z)=H(J\mid Y)$ by the channel assumption. A fixed three-bit message suffices and fewer than seven values cannot suffice on an open patch. This conclusion concerns messages made from the three inward bits. It imposes no restriction on other detector records, protocols allowed to change with the odds, or time sequences.

## 6. A common area integral and a correction one can test

Use $F$ for the matrix of the three work displacements, so $G=F^T F$. The ellipsoid is $F$ applied to the unit ball. For a fixed direction $n$ in this Euclidean work chart, let $h(n)=|F^T n|$ be the distance to the supporting plane with unit normal $n$. From any orthonormal triple of normals,
$$
 A_h=\int_{S^2}h(n)^2\,d\omega=\frac{4\pi}3\sum_{i=1}^3 h(n_i)^2
     =\frac{4\pi}3\operatorname{tr}G .
$$
This integral has units of area. It uses squared **plane distances**. Equations (2)–(3) give the same coefficient at every reference,
$$
 H(J\mid Y)+\frac{3L}{4\pi} A_h=\ln 3+L+V\ln(3/4)
$$
in the registered work unit. Thus the entropy balance using this integral transfers between references. It also transfers between orientations since the squared distances sum to the trace. One held direction has the prediction $h(n_3)^2=1+T-h(n_1)^2-h(n_2)^2$ from the three separate inward rates and two other distances.

The distinction from actual surface area is measurable. Let $z(n)$ be the tangency point. Then
$$
 A_h-A=\tfrac12\int_{S^2}|z(n)-h(n)n|^2\,d\omega .
$$
Indeed $z=h n+\nabla h$ with derivatives on the unit sphere. The tangency parametrization has differential $\nabla^2 h+hI$ on the tangent plane and positive determinant for this ellipsoid. Integrating its determinant gives $\int (h^2+h\Delta h+\det\nabla^2 h)$. The last integral equals $\tfrac12\int|\nabla h|^2$ by integrating the divergence of $(\Delta h)\nabla h-(\nabla^2 h)\nabla h$, using unit Ricci curvature. Integration by parts gives the stated difference. At $r_*$, $A_h=7.4939710472$, the excess is 0.4949089217 and the gain for $A_h$ is 0.0967976643, rounded down within $10^{-10}$.

For the actual ellipsoid surface, strict concavity in $Q$ at fixed $V$ means the local coefficient $L/A_Q$ changes along the nonconstant paths of §3. No fixed finite channel in §5 gives one constant **surface** gain on an open region. A physical application needs independent plane or range measurements to choose the chart and boundary, as well as a law selecting the comparisons and their changes. The result gives neither a proper spacetime calibration nor a first law for quantum entanglement.

Run `python3 -IBS masks.py`. With the model environment run `python3 -IB masks.py --acquire` to repeat all purchases and compare the decompressed archive byte for byte. The numerical bounds use [PRICE](../PRICE.md#checks-and-scope) and the alternating series in $\pi=16\arctan(1/5)-4\arctan(1/239)$.
