# Adding the second trine tightens the noise threshold

**2a and 2b · one sign per report.** In the [same experiment](ROBUSTNESS.md) admit all five preparations Z,L,R,M,N with their complements, all five immediate questions, and the single question comparing to U's payment at $j+4$. On any **one** completed live release the maximum common visibility compatible with a positive matrix calibration and the common antipodal center satisfies

$$
 0.9882227529 < v_* < 0.9882227531.
$$

The three-preparation optimum was $0.9927271762\ldots$. The [replay](five_visibility.py) checks the five signed delayed counts on all 256 completed books. They are $(4,-6,0,-6,0)$ or $(4,-6,0,0,-6)$ per eight, on 128 books each. Exchange M and N on both sides when needed to use the first convention. Pooling the two patterns equally without this alignment changes the answer, as shown below.

## A realization

Write $s=\sqrt3/2$. Use the five preparation vectors
$$
 u_Z=(1,0,0,1),\quad u_{L,R}=(-1/2,\pm s,0,1),\quad
 u_{M,N}=(-1/2,0,\pm s,1).
$$
For immediate tests $q_i$ replace the last entry by zero. For the delayed test take $q_D=(7/12,-s/2,-s/2,-1/12)$. The observed contrasts between positive and complementary preparations are $u_i^\top q_j$.

For $0.025748930\le r\le0.025748933$ let $t$ be the positive solution of
$$
 t^2+(4+10r^2)t=r^2(41+54r).
$$
Put
$$
 c=(42-12t+54r)^{-1},\quad h=tc,\quad
 a=1-(1-2t)c,\quad b=1-(1+2t)c,\quad
 k=1-(1+t)^2c .
$$
The positive matrix $G$ has diagonal $(b,a,a,c)$ and only off-diagonal entries $G_{14}=G_{41}=h$, $G_{23}=G_{32}=ar$. Indeed $k=b-h^2/c=a(1-r^2)>0$. Use
$$
 x_i=G^{1/2}u_i,\qquad y_j=\sqrt{k}G^{-1/2}q_j .
$$
All are unit vectors by substitution. In particular the delayed squared length is $((7+t)^2+54(1-r)+k/c)/144=1$. Their dot products give visibility $\sqrt k$.

Realize these vectors with the four mutually anticommuting Pauli products $X\otimes I,Y\otimes I,Z\otimes X,Z\otimes Y$ denoted collectively by $\Gamma$. The densities $(I\pm x_i\cdot\Gamma)/4$ and signed observables $y_j\cdot\Gamma$ give the desired probabilities. All equal public mixtures have equal densities since the questions span four dimensions. Any lower visibility follows by attenuating the observables, using a common density for all preparations at zero.

The other questions depending only on the five-code path fit too. For a column $g$ of five signs in [code order](ROBUSTNESS.md#additional-code-questions) use $q=(A,\sqrt3 B,\sqrt3 C,0)/8$, where
$$
 (A,B,C)=\sum_{\ell=1}^5 g_\ell T_\ell,\qquad
 T=((1,-1,1),(1,1,1),(1,-1,-1),(1,1,-1),(4,0,0)).
$$
Reverse $C$ if M and N were exchanged. The squared length of $y$ is $(A^2+3(B^2+C^2-2rBC))/64$. Direct enumeration gives either a unit direction with $BC=0$ or a value at $r=0$ at most $15/16$, so the result never exceeds one. These columns give the recorded signed counts by direct multiplication.

## Certifying optimality

We choose $r$ so that positive weights $\alpha_i,\beta_j$ give the same second moment
$$
 S=\sum_i\alpha_i x_i x_i^\top=\sum_j\beta_j y_j y_j^\top .
$$
Then the weight totals agree, say $W$, by taking traces. For arbitrary contraction vectors $X_i,Y_j$ in a common real Hilbert space,
$$
 \sum_{ij}\alpha_i\beta_j(x_i^\top S^{-1}y_j)(X_i\cdot Y_j)\le W .
$$
Indeed the matrices with columns $\sqrt{\alpha_i}S^{-1/2}x_i$ and $\sqrt{\beta_j}S^{-1/2}y_j$ have orthonormal rows. Their cross product (first transposed times second) is a contraction. Apply Cauchy–Schwarz to the lists $\sqrt{\alpha_i}X_i$ and $\sqrt{\beta_j}Y_j$. At $X=x,Y=y$ the left side is $\mathrm{tr}(S^{-1}SS)=W$. Higher visibility would increase it strictly. The [common-center argument](ROBUSTNESS.md#four-questions-and-a-test-for-arbitrary-data) supplies such contraction vectors in every dimension.

Here are explicit weights. Set $U=b+h,V=h-b/2,J=h+c,H=c-h/2$. Choose
$$
 P=\frac{k}{8a^2r},\quad D=\frac{k}{24a(1+r)H},\quad
 Z=\frac{-7k/144-2VHP}{UJ}.
$$
Take $\alpha_Z=Z$, $\alpha_L=\alpha_M=(P+D)/2$, $\alpha_R=\alpha_N=(P-D)/2$. Set
$$
 B=\frac{a^2(1+r^2)P}k-\frac14,\quad
 E=-\frac{2Va(1+r)D}{k}-\frac7{12},\quad
 Y=\frac{ZU^2+2PV^2}k-\frac B2-\frac{49}{144}.
$$
Use $\beta_Z=Y$, $\beta_L=\beta_M=(B+E)/2$, $\beta_R=\beta_N=(B-E)/2$, $\beta_D=1$.

Conjugate the required equality by $G^{1/2}$. These choices match entries 23, 24, 14, 22, 12, 11 respectively. Symmetry exchanging the transverse coordinates leaves only entry 44,
$$
 ZJ^2+2PH^2-k/144=0 .
$$
The [rational interval replay](five_visibility.py) proves opposite endpoint signs, strict positivity of the weights throughout and the visibility bounds above. A root exists by continuity. Every such root gives both an attaining calibration and the corresponding upper bound, so the visibility is fixed.

## A pooling control with a different threshold

Keep the M and N labels fixed and blend the two patterns equally for every preparation, without revealing the opening to the recipient. The last two delayed contrasts become $-3/8,-3/8$. The first trine still requires $v\le\sqrt{68/69}$. This time that value suffices on all five preparations.

Indeed write $n_i$ for the first three entries of $u_i$. At this threshold take $x_i=(v n_i,1/\sqrt{69})$, $y_i=(n_i,0)$ for the five immediate questions and $y_D=(7/12,-s/2,0,-\sqrt{68}/12)$. All are unit vectors and their dot products give exactly the blended contrasts times $v$. The same Pauli construction works. All path questions fit with $y=(A,\sqrt3 B,\sqrt3 C,0)/8$ in the original labels. Thus on the common-center assumption an equal blend can conceal the stricter threshold seen on either individual family.

Run `python3 -IBS five_visibility.py` alongside [robustness.py](robustness.py). The score uses observed sign frequencies. The matrix model and uniform loss of visibility are comparisons supplied for this calculation.
