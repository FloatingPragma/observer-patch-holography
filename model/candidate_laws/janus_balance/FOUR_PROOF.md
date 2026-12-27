# Deriving a three-contact test

The [experiment](FOUR.md) uses the Janus Balance service. Janus is the reference candidate and the final law is unknown. This calculation gives a sufficient preparation in a specified family. The inverse step designs the apparatus. The forward step checks what the actual reset mixture and detector imply independently.

## 1 · What goes wrong with simply joining two paths

Use four spin factors for the local product comparisons. Each end uses its own frame with port 0 on $Z$. At each interior home take $X$ along the difference of ports 4 and 5, $Y$ along their sum and $Z$ along the difference of ports 0 and 1, all normalized. This is a right-handed frame in the positive ring convention of the [shorter path](PATH.md). The [checks](test_four.py) compare every native dot product. Take the three recorded opening parities $l,m,r$ and put

$$
A=l Z_1 X_2,\qquad B=mY_2 Y_3,\qquad C=r X_3 Z_4,\qquad J=AC .
$$

Consecutive terms anticommute. $A,C$ commute, and $J$ commutes with all three. Consider the response table

$$
16\rho=I+a A+c C+b B+d J+e JB .
$$

Here $JB=-lmr Z_1 Z_2 Z_3 Z_4$. The last two coefficients affect only comparisons involving all four homes. In the block $J=j$ the table reduces to $(1+jd)I+(a+jc)A+(b+je)B$. For a faithful table define

$$
p_j^2=(a+jc)^2+(b+je)^2,\quad
D_j=(1+jd)^2-p_j^2,\quad
f_j=\frac{\operatorname{atanh}(p_j/(1+jd))}{p_j}.
$$

Use the continuous limit at zero. Apart from a common scalar the logarithm in this block is

$$
\tfrac12\log D_j\,I+ f_j((a+jc)A+(b+je)B).
$$

Thus absence of a four-home term requires **both** $d=ac+be$ and $f_+(b+e)=f_-(b-e)$. These conditions also suffice in this family. They remove the $J$ and $JB$ terms respectively.

For example, join two of the [previous middle inputs](PATH.md#2a--recover-the-generator) with independent outer choices and the same middle sign up to the recorded parity. Set $g=1/\sqrt5$, $s=(1+g)/2$, $U=\sqrt s$ and $V=\sqrt{1-s}$. Give the outer components length $U$ on $X$ and the inner components length $V$ on $Y$. The unattenuated mixture has $a=c=U,b=V^2,d=ac,e=0$. One eigenvalue vanishes since $1-d=b$. Independent noisy reversals can restore faithfulness but still leave $d=ac,e=0$. For any faithful such table with $abc\ne0$, the determinants are equal and $p_+\ne p_-$. At fixed $D>0$, $f=\operatorname{asinh}(p/\sqrt D)/p$ is strictly decreasing for positive $p$ since it averages the strictly decreasing function $1/\sqrt{D+t^2}$ from zero to $p$. Hence a $JB$ term remains. This obstruction dictates a change of joint preparation.

## 2a · Work backwards from the far answer

Require a symmetric positive adjacent generator $H=h[\kappa(A+C)+B]$, where $h=\operatorname{atanh}g$ is the [single-contact coefficient](CONTACT.md#2a--what-the-modular-step-would-do). This fixes the middle strength by design. Ask for complete transfer of the transverse component to a question involving the far sign at some real parameter. This is a useful design condition even though the two tested settings sample only part of that transfer.

Let $Q_0=X_1$ with $X_1$ the unit component of port 1 perpendicular to port 0. Recursively multiply on the left by $-\mathrm i$ times $A,B,C$ in that order. This gives
$Q_1=lY_1X_2$, $Q_2=-lmY_1 Z_2 Y_3$ and $Q_3=-lmrY_1 Z_2 Z_3 Z_4$.
Conjugating $Q_0$ by $\exp(-\mathrm i tH)$ gives the linear combination with coefficients $v=(v_0,v_1,v_2,v_3)$. In the parameter $\theta=2ht$ the commutators give

$$
v'=(-\kappa v_1,\ \kappa v_0-v_2,\ v_1-\kappa v_3,\ \kappa v_2),\qquad v(0)=(1,0,0,0).
$$

The even positions satisfy $v_{\rm even}''=-M v_{\rm even}$ where

$$
M=\begin{pmatrix}\kappa^2&-\kappa\\-\kappa&1+\kappa^2\end{pmatrix}.
$$

Both eigenvectors have nonzero overlap with the starting vector. The frequencies are $(\sqrt{1+4\kappa^2}\pm1)/2$. For both even entries to vanish the two phases must be odd multiples of $\pi/2$. Their difference is $\theta$, so the earliest possible positive parameter is $\pi$. Choose the smallest positive frequencies meeting this condition, $1/2,3/2$. This gives $\kappa=\sqrt3/2$. With $z=\sin(\theta/2)$ and $c_0=\cos(\theta/2)$, substitution in the differential equation gives

$$
v=(c_0^3,\sqrt3 c_0^2 z,\sqrt3 c_0 z^2,z^3).
$$

At $\theta=\pi$ the last entry alone remains. This proves attainment and the specified minimum in this family. Neither the family nor complete transfer is forced by the OPH axioms.

## 1 · Construct the actual resets

In the two blocks of $J$, $H$ has eigenvalues $\pm 2h$ and $\pm h$ respectively. Expanding the normalized exponential gives the [planned coefficients](FOUR_PLAN.md) with $c=a$. They are targets for the construction. No matrix is sent through a contact.

Open simultaneously on the outer two contacts and next on the inner one. Use the existing [orientation sharing](CONTACT.md#1--change-one-orientation) independently on each contact. Given the public prefix, let $u,v$ be the private axial signs at the two ends and $w$ the left interior's private sign on the middle contact. They are independent and fair. The two outer signs available at the interior homes are $i=lu$ and $j=rv$, and the right interior has inner sign $mw$.

A shared choice at the middle selects one of two rectangles. Its distribution, the cross sign $\zeta$ at the right and the two first-coordinate tickets are additional preparation choices. With first-coordinate signs $\xi,\xi'$ the [resets](four.py) are

| Probability | Near interior | Far interior | Mean of $\zeta$ |
| ---: | --- | --- | ---: |
| $s$ | $(Vi\xi,Uw,0)$ | $(Vj\xi',Umw\zeta,0)$ | $b/s^2$ |
| $1-s$ | $(Ui\xi,0,Viw)$ | $(Uj\xi',0,Vjmw\zeta)$ | $-e/(1-s)^2$ |

Both are native port addresses. With $\sigma=\sqrt{d-a^2}$ choose the conditional means of both first-coordinate signs in row order as

$$
\mu_1=(a-\sigma V/U)/V,\qquad \mu_2=(a+\sigma U/V)/U.
$$

These and the cross means are strictly between −1 and 1. The service uses enclosing intervals on the private ticket thresholds. The signs are independent conditional on the rectangle except that the tied control sets $\xi'=\xi$.

**Forward check.** Averaging the actual products gives $sV\mu_1+(1-s)U\mu_2=a$ on each outside term. On $J$ it gives $sV^2\mu_1^2+(1-s)U^2\mu_2^2=a^2+\sigma^2=d$. The two remaining products give $b$ and $e$ by the displayed cross means. Other nonconstant terms vanish by the fair signs or disjoint coordinate supports. Thus the log has exactly the required adjacent form. In tied, only $d$ changes to $2s(1-s)$. The generator acquires a four-home term. Each proper subset of the four factors has the same response table in both preparations.

## 2b · Implement the transported question

Use $\alpha=2\pi/5$ and $\theta=k\alpha$ from the original calibration. The receiver's port 1 is $gZ_1+2gX_1$. Its axial component is fixed. Write $f=\sqrt{v_2^2+v_3^2}$ and $j_0=\sqrt{v_1^2+f^2}$. The service reads in reverse order along the path.

1. Read the sender on $Z_4$, giving $\lambda$.
2. Read the far interior on $(v_2Y_3+r\lambda v_3 Z_3)/f$, giving $\beta$.
3. Read the near interior on $(v_1X_2-m\beta fZ_2)/j_0$, giving $\chi$.
4. Read the receiver on $gZ_1+2g(v_0X_1+l\chi j_0Y_1)$.

All directions are unit for the tested settings. Sum over the preceding answers using the two effects of each binary question. The resulting signed observable is exactly $gZ_1+2g\sum_i v_i Q_i$. This gives a local implementation on fresh product inputs. It does not preserve those probes for another incompatible question.

## 2b · Which generator could explain the same probe?

For the signed remote score $T$ in the [reader](FOUR.md), project the changed question onto the term with all four signs and average over the three public parities. Put $c=a$, $t=k\alpha/(2h)$, $\delta=t\log(D_+/D_-)/2$, and $\theta_j=t f_j p_j$. For the two tested reference families $b>e$. The result is

$$
T=(1-g^2)\sin\alpha\,s\cos\delta
\left[\cos\theta_+\sin\theta_- -
\frac{b+e}{p_+}\sin\theta_+\cos\theta_-\right].
$$

To see the projection, $X_1$ exchanges the two $J$ blocks and reverses the $A$ term. Multiply the two block exponentials on either side of $X_1$ using the logarithm above. The $B$ coefficient of their product in block $j$ is $\mathrm i j$ times the bracket times $\exp(-\mathrm i j\delta)$. The $JB$ component therefore carries $\mathrm i\cos\delta$ times the bracket. Multiplication by $X_1$ converts it to the desired $lmrY_1Z_2Z_3Z_4$ term. Other parities cancel in the reader's average. In particular a $BC$ contribution in tied need not vanish for each parity separately. The [checks](test_four.py) compare the interval formula with direct diagonalization averaged over all eight sectors.

For the ordinary preparation the bracket becomes $-\sin^3(k\alpha/2)$ and $\delta=0$. The tied probe still uses the original settings. Its actual answers can therefore disagree with its own generator. This is why a successful relay alone cannot identify modular evolution.
