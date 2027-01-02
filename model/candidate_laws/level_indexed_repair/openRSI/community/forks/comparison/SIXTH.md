# Predicting the comparison of 96 with 0

**2a and 2b · A finite test at 33.** Use [the eight surveys](MASKS.md) on level-indexed repair v0.1, Level 2, seed 1492. Five measured squared work distances around 33 and the proportion of triple contacts permit two answers for the comparison between 96 and 0. The alternatives predict **opposite changes** for two pools with exactly the same conditional entropy, volume and sum of squared distances from 33. Requiring the same positive-gain saturated entropy and ellipsoid-area bound at the two pools selects the answer seen in the work records, without fitting the gain. A second calculation forces this work comparison on all eight surveys by linear pooling alone once triple contact frequency supplies the squared volume factor.

This tests a finite implication on a work calibration. Whether proper distances obey this calibration, whether the same contact count supplies their volume, and which boundary a physical detector measures remain open. It does not establish focusing or a gravitational field equation.

[Replay](sixth.py) · [Signed purchases](masks.gz) · [The archived source](../source/README.md) · [The separate direct comparison](DIRECT.md)

## Inputs and withheld comparison

Use the seventeen-worker release with 14 million extra units at 58. Start after 4,096 cleared entrances at 56 and count the next 284,397 cuts, weighted by intervening net expenditure at 58. Match individual payments by ordinal. These are observer records on their own books. The pooling weights describe comparisons of the archive. They do not introduce a common time or a new release.

At each cut, $J$ is 33's last door among $96,38,0$. Let $Y$ be those neighbours whose last issue went to 33. A triple contact means $|Y|=2$, since the contacts are $Y\cup\{J\}$ with $J\notin Y$. Use the masks of [§2](MASKS.md#2-eight-selections-and-the-independent-work-purchases) in the order of those three neighbours. In each selected survey normalize the counts before pooling. Conditional on $Y$, all $3-|Y|$ remaining choices of $J$ are equiprobable, verified separately under both receipt priorities.

In the corresponding work survey let $W$ map extra purchases into complete turns at $(33,96,38,0,64)$. The five independent full-turn purchases determine each squared contrast
$$
 d_{ij}=(e_i-e_j)^TW(e_i-e_j).
$$
The replay solves for each contrast from the differences of turns in the signed suffixes with measured returns added to funding. It checks the one-unit-short control. It first uses only the three centre distances and the two successive neighbour distances $d_{96,38},d_{38,0}$. It compares with $d_{96,0}$ only at the end. This is a retrospective holdout of a calculation from the same purchases. The five inputs and the sixth share raw records.

For hypotheses about geometry take $G$ to be the Gram matrix of displacements from 33 in the stated order and impose $\det G=V=\Pr(|Y|=2)$. That identification is checked for work in [MASKS](MASKS.md). We do not use any identification of a pair contact with a principal minor to choose the missing contrast. Write
$$
 G=\begin{pmatrix}B&p&z\\p&C&q\\z&q&E\end{pmatrix}.
$$
The three diagonal entries are the centre distances squared. Obtain $2p=B+C-d_{96,38}$ and $2q=C+E-d_{38,0}$. The determinant condition gives
$$
 z_\pm=\frac{pq\pm\sqrt{(BC-p^2)(CE-q^2)-CV}}{C},\qquad d_{96,0}=B+E-2z.
$$
Each root gives a positive definite matrix on every test below. The two options are genuine alternatives on these five inputs and this volume, as in [the two completions for direct advances](HULL.md#the-missing-distance).

For the full work calibration there is a simpler identity. The measured response in [MASKS](MASKS.md) gives $G\mathbf 1=\mathbf 1$, which would fix $z=1-B-p=1-E-q$ at once. The two tests below give alternative sufficient conditions without imposing these row sums or identifying pair contacts with principal minors. The replay checks the row sums only after reading the sixth contrast. All three routes use some of the same records. The [direct calls and funding-time control](CALLS.md#equal-work-and-equal-triple-frequency) illustrate why the entropy and volume premises should be checked on each preparation.

## Two equal-entropy pools

For the three branch responses $r_i$ use the [positive pooling weights](MASKS.md#what-is-varied) of the eight normalized work and contact surveys. Start at $r=(30/77,3/7,4/11)$ with odds $X_i=r_i/(1-r_i)$, hence $X=(30/47,3/4,4/7)$. Let $m$ be their mean. With indices taken cyclically, set
$$
 X_i(u)=m+\frac{(1-3u^2)(X_i-m)-2u(X_{i+1}-X_{i-1})}{1+3u^2}.
$$
Convert back by $r_i(u)=X_i(u)/(1+X_i(u))$. This preserves the sum of the odds and the sum of their squares, hence $e_1=\sum X_i$ and $e_2=\sum_{i<j}X_iX_j$. Both $u=0$ and $u=1/200$ use strictly positive weights on every mask.

Direct summation of the two pooled tables gives the same probabilities for $|Y|=0,1,2$ in order,
$$
 (141/385,\ 2579/5390,\ 837/5390).
$$
Thus both have $H=H(J\mid Y)=(141/385)\ln3+(2579/5390)\ln2$ and $V=837/5390$. Both give $T=\operatorname{tr}G=9643/5390$ from the three measured centre distances. Put $Q=BC+CE+EB-p^2-q^2-z^2$, the sum of the order-two principal minors.

| $u$ | root | squared comparison $d_{96,0}$ | $Q$ |
|---|---|---|---|
| $0$ | $+$ | $2031/2695$ | $509/539$ |
| $0$ | $-$ | $49494/36505$ | $5343146/5439245$ |
| $1/200$ | $+$ | $81220266/107808085$ | $509/539$ |
| $1/200$ | $-$ | $9586194119032661/7069356264757710$ | $52043054437969480321339/52978584780611723472624$ |

**Finite implication.** Suppose the boundary is the least-volume centred ellipsoid through the three displacements, with ordinary surface area $\mathcal A$, and both pools saturate the same fixed-volume ceiling for $H+\eta\mathcal A$ with one $\eta>0$. Equal $H$ forces equal area. At fixed $V,T$ the area is strictly increasing in $Q$ by the argument below. The two possible sets of $Q$ intersect only at $509/539$. Hence both roots must be $+$ and the squared comparison **decreases**. Choosing the other root in both surveys would make it increase. The replay checks this prediction against the held contrast. A common upper bound without saturation at both points would not by itself give equal areas.

## Why ordinary ellipsoid area distinguishes the alternatives

Write $G=F^TF$. The [ellipsoid argument](../../../../experiments/tidal_shape/reply_area/three/SURFACE.md) gives the image by $F$ of the unit ball. Its surface multiplies each unit-sphere area element of normal $n$ by $\sqrt{n^T\operatorname{cof}(G)n}$. The Gaussian integral there applies to any positive definite $G$. In the present notation
$$
 \mathcal A=\pi\int_0^\infty [1-D(t)^{-1/2}]\,t^{-3/2}\,dt,\qquad
 D(t)=\det(I+t\operatorname{cof}G)=1+Qt+VTt^2+V^2t^3 .
$$
The last identity follows by multiplying the three factors with coefficients $V/\lambda_i$ for the eigenvalues $\lambda_i$ of $G$. It requires no unit eigenvalue, a property that the competing completion need not have. With $V,T$ fixed, larger $Q$ increases every integrand for $t>0$. The derivative is finite and strictly positive,
$$
 \mathcal A_Q=\frac{\pi}{2}\int_0^\infty t^{-1/2}D(t)^{-3/2}\,dt.
$$
All four options have $Q<1$, $VT<1/3$, $V^2<1/27$. Hence $D(t)\le(1+t/3)^3$. Substitution of $t=3s/(1-s)$ gives $\mathcal A_Q\ge16\pi\sqrt3/35>2$. The smallest nonzero difference of $Q$ across the table exceeds $9\cdot10^{-6}$. The implication therefore also holds with one-sided ceiling deficits each at most $18\cdot10^{-6}\eta$ given exact $H,V,T$ and the five exact contrasts.

This monotonicity follows from the chosen boundary. It is not a measurement of that boundary by the books. For example, integrating the squared supporting distance over the sphere gives $4\pi T/3$, exactly equal for all four alternatives. Even the three ordinary projected areas perpendicular to the displacement directions have squares $\pi^2V/G_{ii}$, independent of the missing contrast. The two prescriptions cannot be distinguished on those data alone.

## A local test with only one stationary reference

The preceding finite comparison asks for saturation at two points. For a differentiable two-sided family one can instead ask only for $\dot H+\eta\dot{\mathcal A}=0$ at the reference. Here and below the change of odds is a variation of the specified pooling.

Write $(x,b,c)=X$, $A=1+e_1+e_2$, $D=3+2e_1+e_2$ and $P=(1+x)(1+c)$. Inserting the five work contrasts from [the measured response](MASKS.md) gives
$$
 G_{ii}=(A+X_i)/D,\qquad p=(1+c)/D,\qquad q=(1+x)/D,\qquad
 V=e_2/D .
$$
Substitution into the determinant quadratic yields
$$
 z_+=(1+b)/D,\qquad z_-=z_+-2b/(A+b),\qquad
 Q_+=(2e_1+3e_2)/D,\qquad Q_--Q_+=\frac{4bP}{D(A+b)^2}.
$$
Along the displayed circle $H,V,T,Q_+$ are constant and $P=A-(1+e_1)b+b^2$. With $S=1+x+c$, differentiation at fixed $e_1,e_2$ gives
$$
 \frac{dQ_-}{db}=\frac{4[P(P-b)+b^2(P-(S+1)(S-b))]}{D(A+b)^3}.
$$
It equals $1220624921/88057602380>0$ at the reference. Throughout the response box $S<9/4$, $P\ge27/11$ and $3/5<b<5/6$. The bracketed numerator is at least
$$
 \frac{27}{11}\left(\frac{27}{11}-\frac56\right)
 +\left(\frac56\right)^2\left[\frac{27}{11}-\frac{13}{4}\left(\frac94-\frac35\right)\right]>0.
$$
Also $db/du=2(x-c)>0$ at $u=0$. The two roots are separated, so continuity at the reference rules out jumping between them arbitrarily close to it. The minus root would give $\dot H=0$ and $\dot{\mathcal A}>0$. Thus **stationarity at this one reference in this one direction selects the plus root for every positive gain**. This is a necessary test. On the actual work chart the [fixed-volume tangent argument](MASKS.md) gives stationarity in all directions at the reference. Applying that argument to physical area still requires an independent calibration.

## A separate work check with no entropy gain

In each pair of masks $(0,2),(1,3),(4,6),(5,7)$, only the selection at leaf 37 changes. Hold $x,c$ fixed and mix the two normalized survey tables and the two response matrices with the same weight. This means any squared work contrast, including the withheld one, is affine in that weight. The triple and the five inputs obey the response formulas above along this line. Indeed $V$ and each of the five Gram entries are affine in $w=1/D$ when only $b$ varies. The normalized table entries $X_Y/D$ are affine in $w$ too. Thus the parameter $w$ itself interpolates linearly between the endpoints.

Put $K=2+x+c$. Then $A+b=P+Kb$ and $D=P+K(1+b)$. The shorter squared comparison $d_+$ is affine in $w$. The longer squared comparison is
$$
 d_-=d_++4h(w),\qquad h(w)=\frac{b}{A+b}
 =\frac{1-(P+K)w}{K(1-Kw)},\qquad h''(w)=-\frac{2P}{(1-Kw)^3}<0 .
$$
At the midpoint the longer candidate exceeds even the average of the two longer endpoint options. The shorter midpoint option is exactly the average of the two shorter options. Any longer endpoint would make that average too large. Thus requiring the triple determinant at the endpoints and midpoint forces the shorter comparison at both endpoints. This uses the measured five contrasts, the triple and the stated pooling convention alone. It tests neither physical area nor the choice of entropy.

On all four mask pairs the replay checks the inequalities exactly. For example, masks 0 and 2 give $3392019/4432864$ and $1342220/1754091$. The held calculation from differences of complete turns agrees in all eight cases. The one-unit-short purchase fails to close at 33 and 0, as in the original survey.

Run `python3 -IBS sixth.py` in the comparison directory. The replay uses the archived records and standard-library rational arithmetic. It performs no new release.
