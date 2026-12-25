# Can complete books give an entropy ceiling?

**No at the planned 75% agreement, at every entry. A follow-up with a gain chosen from the calculation gives a ceiling for a statistical ruler at one early reading.** In Janus Crossing a survey of complete local books admits a strict local maximum of entropy plus the leading area term near 99.5% agreement of two authors. The survey keeps the address of the book it reads. Pooling every book into one record loses this result. At entry 10, varying the agreement rate cannot rescue either preparation.

[Janus](../janus/README.md) is the reference candidate. The final law remains open. This test follows the [Janus survey](../janus/SURVEY.md). It uses the same three preparation coordinates and a different instrument. No part of the argument identifies statistical volume with proper volume.

[Plan](RULER_PLAN.md) · [Reader](ruler.py) · [Records by address](ruler.json) · [Curvature](area.py) · [Sign checks](test_area.py) · [Two receivers at three resolutions](REGION.md)

## 2a · What can the reader learn?

Use the [two-sender comparison](CONTRAST.md). Select the original or changed difference mask. Write $a,b$ for the signs at launch of authors 74 and 76. Give the pair probabilities

$$
p_{ab}=(1+ax+by+abz)/4
$$

in the interior of the simplex. All other launch signs are independent fair signs. This distribution and the independent ideal Janus draws are supplied. The 80 single launches and 32 mixtures in each arm test the reader. They are the original settlements, outside this probability calculation.

**One fixed view.** Give the reader any fixed set of complete local books through specified entries. The packet list is a linear function of the launch bits. Let $N$ be the image of the 78 other bits. Each pair of signs produces a uniform translate of $N$. Any two translates coincide or are disjoint. The remaining page details have the same conditional law given the packets and add constant conditional entropy by the [complete word count](CONTRAST.md#which-entropy-changes).

Consequently the reader gets exactly one of five experiments for this family. The quotient by $N$ has rank zero, one or two on the two author bits.

| Mark | Distinguishable | Varying part of the entropy |
| --- | --- | --- |
| – | Nothing | 0 |
| x, y or z | One sign or their product | $h(x),h(y)$ or $h(z)$ respectively |
| F | Both signs | $H(p)$ |

Here $h(s)$ is the binary entropy at probability $(1+s)/2$ and $H$ is Shannon entropy in nats. For the four possibilities other than F the three-coordinate Fisher metric has rank at most one. For F the map $p\mapsto 2\sqrt p$ places the full metric on a sphere of radius two. Every sufficiently small ball of fixed statistical volume has exactly the same area wherever it fits. Thus no **fixed** view gives both a three-dimensional metric and an area response to the changing entropy in this model.

**One named home per release.** Now choose a home uniformly, independently of the launch, and include its identity in the reading. Retain its complete prefix. This is a survey design. The table counts addresses in order F, x, y, z. The remaining homes are blind to all three questions. Entries count local deliveries after launch.

| Entry | Original | Changed |
| --- | --- | --- |
| 0 | 0, 1, 1, 0 | 0, 1, 1, 0 |
| 1 | 0, 4, 4, 0 | 0, 4, 4, 0 |
| 2 | 2, 8, 8, 0 | 2, 8, 8, 0 |
| 3 | 2, 8, 8, 0 | 5, 9, 9, 0 |
| 4 | 2, 8, 8, 0 | 7, 9, 9, 0 |
| 5 | 3, 9, 9, 0 | 11, 10, 10, 0 |
| 6 | 4, 9, 9, 0 | 15, 10, 9, 0 |
| 7, 8 | 4, 9, 9, 0 | 20, 9, 9, 0 |
| 9 | 4, 9, 9, 1 | 22, 10, 9, 3 |
| 10 | 4, 10, 9, 2 | 23, 15, 12, 6 |
| 11 | 4, 17, 14, 2 | 32, 12, 13, 10 |

Each [prefix line](ruler.json) lists homes 0 through 79, then the joint reading of 13 and 16. The latter first sees z at 10 or 8 and never learns either sign. Across the single and joint views all 9,728 readable answers in the original arm and 22,464 in the changed arm agreed with the two authors. These answers overlap. An F view tests three questions on one pair of signs.

## 2b · From these counts to curvature

Divide the four counts by 80 to give $f,u,v,w$. Up to a constant the survey entropy is

$$
S=f H(p)+u h(x)+v h(y)+w h(z).
$$

The Fisher metric is $g=-\partial^2 S$ because the outcome probabilities are affine. The alternative entropy when all authors compare is $H(p)$ up to a constant. Keep the **same survey metric** for both entropy tests.

On the line $x=y=0$ put $U=1-z^2$, $K=f(f+u+v)$ and $D=K+uvU$. For $f>0$ the metric and its scalar curvature are

$$
g=\frac1U
\begin{pmatrix}
 f+uU & -fz & 0\\
 -fz & f+vU & 0\\
 0&0& f+w
\end{pmatrix},
\qquad
R=\frac{3f^2D-4Kuvz^2}{2(f+w)D^2}.
$$

To derive $R$, let $G$ be the upper block, $b=g_{zz}$ and $M=G^{-1}G'$ with primes along $z$. Simultaneous reversal of the two signs kills all first metric derivatives with an odd number of transverse indices in the symmetric cubic $\partial g$. The remaining entries are $G'$ and $b'$ with their permutations. The [Hessian curvature formula](../janus/SURVEY_PROOF.md) gives

$$
4bR=3\operatorname{tr}(M^2)-(\operatorname{tr}M)^2-2(b'/b)\operatorname{tr}M.
$$

Substitution of $\det M=-f^2/(UD)$ and $\operatorname{tr}M=2z/U-2uvz/D$ yields the expression above. The [independent calculation](area.py) differentiates every outcome before restricting to the line. It contracts $4R=\sum g^{ij}(\operatorname{tr}(C_i C_j)-\operatorname{tr}(C_i)\operatorname{tr}(C_j))$ with $C_i=g^{-1}\partial_i g$, including terms through second order in the chosen direction. This also supplies derivatives off the line.

## Test at fixed statistical volume

At volume $4\pi\ell^3/3$ use the [leading area term](../janus/SURVEY.md#the-smallest-calibration-test) $-(2\pi/15)\ell^4 R$. Test the score $E-\lambda R$ for either entropy $E$. Let $B=f+w$ for $S$ and $B=1$ for $H$. For $0<z<1$ and positive $f,u,v$ the derivative $R'$ is negative. The only possible positive gain is

$$
\lambda=-B\,\operatorname{atanh}(z)/R'.
$$

Both transverse slopes vanish by simultaneous sign reversal. For negative $z$ reverse one author's sign. At zero agreement contrast both first derivatives vanish and there is no nonzero calibration signal.

**Planned result.** At $z=1/2$ the first two entries have singular metrics. At every later entry the calibrated score has a positive second derivative along $z$, with one exception. In the changed arm at entry 11 it rises along $(1,-1,0)$. Thus none gives a ceiling, for either entropy.

**Entry 10 at any nonzero contrast.** Write $L=z+z^3/3+z^5/5$, a lower bound for $\operatorname{atanh}(z)$. The [exact checks](test_area.py) establish two strict inequalities in each arm.

- For $0<z\le 1/2$, $L R''/R'>1/U$. The calibrated score rises to second order along $z$.
- For $1/2<z<1$ and $d=(1,-1,0)$, $L R_{dd}/R'>(2f/(1-z)+u+v)/B$ for the survey entropy. For the full entropy replace the right side by $2/(1-z)$. The score rises along $d$.

Even the first derivative requires different gains. The ratio $R'_{\rm original}/R'_{\rm changed}$ exceeds 13 for all $0<z<1$. The changed arm needs over 13 times the original gain with full entropy and over $13(29/6)$ times with survey entropy.

## An early ceiling

**Follow-up after seeing the failed test.** At entry 2 of either arm and entries 3 and 4 of the original arm, take any $\lambda$ between 0.00234 and 0.00236 inclusive for the full entropy. There is a strict local maximum at fair individual signs with $0.989<z<0.991$, or agreement between 99.45% and 99.55%. The gain interval was chosen from the calculation. The law has yet to select a reference or a gain.

The derivative $-\operatorname{atanh}(z)-\lambda R'$ has opposite signs, positive then negative, at the ends. The Hessian is negative definite along this segment. Sign reversal separates the axial direction. Exchange symmetry separates $(1,1,0)$ and $(1,-1,0)$. The checks bound the three second derivatives strictly below zero at both extreme gains, hence throughout by linearity. This gives a unique root on the segment and a strict maximum against arbitrary nearby changes of the three coordinates. For the survey entropy multiply the gain by $f=1/40$. The extra terms $u h(x)+v h(y)$ preserve the maximum.

**How the signs are checked.** Map a positive variable $t$ onto a rational interval $(a/b,c/d)$ by $z=(a+ct)/(b+dt)$. After clearing positive powers of $b+dt$, the numerator and denominator of each required positive function have nonzero coefficients of the same sign. The [tests](test_area.py) check these coefficients exactly. They bound the endpoint logarithms by extracting powers of two from the odds and bounding the remaining inverse hyperbolic tangent series by a geometric tail.

The calculation concerns the leading term. A single whole-book entropy cannot have the required scale dependence at two radii. The [two-receiver comparison](REGION.md) tests a way around this obstruction with different records at each resolution.

~~~sh
python -B -m model.candidate_laws.janus_crossing.ruler
python -B -m pytest -q model/candidate_laws/janus_crossing/test_area.py model/candidate_laws/janus_crossing/test_contrast.py
~~~
