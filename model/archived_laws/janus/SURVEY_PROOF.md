# Proof of the statistical ceiling

[Experiment, assumptions and claims](SURVEY.md) · [Exact checks](survey/ceiling.py) · [Numerical values](records/survey/results.json)

Use $h=1/6$ unless specified. The outcome probabilities are affine,
so $g$ is the Hessian of $\sum P\ln P$. Write $T=\partial g$.
With all indices lowered the Christoffel symbols are $T/2$.
In the curvature difference the fourth derivatives cancel. Contracting
the two remaining products gives $4R=\|T\|_g^2-\|\operatorname{tr}_g T\|_g^2$.
The sign convention gives $R=3/2$ for the four-outcome simplex.
[Direct tensor contraction](survey/tensor.py) differentiates this
identity with exact arithmetic.

## One derivative and three curvatures

At $x=y=0$ use orthonormal coordinate combinations
$+,-=(x\pm y)/\sqrt2$ and retain $z$. The diagonal entries of the
metric are $A-zC,A+zC,C$ where

$$
A=E\frac{i^2}{1-i^2j^2z^2},\qquad
C=E\frac{i^2j^2}{1-i^2j^2z^2}.
$$

These follow by summing over the two verdicts before averaging the
settings. Simultaneous sign reversal and exchange of authors leave only
$T_{++z},T_{--z},T_{zzz}$ and their permutations. They are the
$z$ derivatives of the respective entries. Denote the logarithmic
derivatives by $a,b,c$. The [scalar formula](survey/fisher.py) is

$$
R=\frac{a^2+b^2-ab-(a+b)c}{2C}.
$$

For $H$ the first derivative in $z$ is $-\operatorname{atanh}z$.
Its Hessian is diagonal with entries $-1/(1+z),-1/(1-z),-1/(1-z^2)$.
The Hessian of $R$ is diagonal by the same two symmetries.

## Rational bounds

[Polynomial arithmetic](survey/interval.py) writes $R=N/D$ in
$s=z^2$. For a polynomial $P$ of degree $n$ on $[0,L]$, positivity
of every coefficient of $(1+u)^nP(Lu/(1+u))$ proves strict positivity
including both endpoints. All coefficients are checked as fractions.

* Put $f=-dR/ds$. The polynomials $D,D^2 f,D^3[2(1-s)f'-f]$
  have 18, 32 and 49 positive transformed coefficients for $L=0.9$.
  Hence for $z>0$ there, $k=-R_z=2zf>0$ and
  $z(1-z^2)k'-k=2z^3[2(1-s)f'-f]>0$. At stationarity
  $F_{zz}=-1/(1-z^2)+\operatorname{atanh}(z)k'/k>0$.
  Flipping one verdict gives the negative half. At zero, $R_z=H_z=0$,
  so first-order cancellation alone would determine no gain.
* For the rest cancel $(1-s)^3$ from both $N,D$. With
  $B=N'D-ND'$, set $J=2BD+4s(B'D-2BD')$. Then $R_{zz}=J/D^3$.
  The same check at $L=1$ gives $D>0$ and $-971000<R_{zz}<0$.
  Thus throughout $[0.9985,0.9998]$ and $1/3800\le\lambda\le1/3500$,
  $F_{zz}<-333+971000/3500<0$. At the lower endpoint
  $-R_z/3800>3.6>\operatorname{atanh}(0.9985)$.
  At the upper endpoint $-R_z/3500<13/3<\operatorname{atanh}(0.9998)$.
  The exponential series through degree 19 at 7.2 and
  $\ln2>2/3$ suffice for these bounds. Hence $F_z$ crosses zero
  exactly once in the interval.
* **Transverse check.** The exact bounds on $0\le z<1$ are
  $R_{++}>-170$ and $R_{--}>-360000$. Thus near the root
  $F_{++}<-1/2+170/3500<0$ and
  $F_{--}<-1/0.0015+360000/3500<0$. Together these prove a strict
  local maximum for each gain in the stated interval.

## Why 76 evaluations suffice

Let $d=(1-z^2)(1-z^2/5)(1-z^2/25)$ and $K=\det(dg)$ on the axis.
For a variation $(x,y)=td(1,1)$, set $M=dg$, $U=d^2T$ along the line.
Each outcome denominator at $t=0$ is $1+uvijz$ and divides $d$.
Expanding its reciprocal proves that at order $t^k$ the entries of
$M,U$ have degrees at most $5(k+1),5(k+2)$ in $z$. The adjugate and
determinant of $M$ have bounds $5(k+2),5(k+3)$. From the scalar
contraction $4R$ has denominator $d\det(M)^3$, and numerator built
from three adjugates and two $U$ factors, of degree at most $5(k+10)$.

Both numerator and determinant are even in $t$ by simultaneous
reversal. The coefficient of $t^2$ in $R$ is $d^2 R_{++}$. Therefore
$K^4d^3 R_{++}$ is a polynomial of degree at most 75. The numerator
terms have bounds $60+15$ and $50+25$. A flip of the second verdict
gives $R_{--}(z)=R_{++}(-z)$.

[Exact interpolation](survey/ceiling.py) recovers that polynomial at
$z=m/39$ for the 76 integers $-38\le m\le37$. This fixes it uniquely.
Direct evaluations check both signs at three further points.
For each claimed transverse bound, add the corresponding positive
multiple of $K^4d^3$ to its numerator and cancel $(1-z)^7$.
Each result has 68 strictly positive transformed coefficients at
$L=1$. The denominator is positive in the interior.

## Why the radius matters

For $0<\lambda\le1/4000$ there is **no nonzero stationary point on
the symmetric line**. Since $R_z<0$ for $z>0$, it suffices to prove
$Q=\operatorname{atanh}z+R_z/4000>0$. The sign of $Q'$ is the sign
of $4000D^3+(1-s)J$. Its transformed coefficients on $[0,1]$ have
34 positive, eight negative and one positive sign in that order.
Descartes' rule gives at most two interior roots. The signs of $Q'$
at $0,0.9974,0.9975$ are $+,-,+$. Thus the sole interior minimum
lies in $[0.9974,0.9975]$. There
$Q\ge\operatorname{atanh}(0.9974)+R_z(0.9975)/4000>3.32-3.26$.
For the first bound use $\ln(768)/2$ and the first four terms of
$8\operatorname{atanh}(1/3)+\operatorname{atanh}(1/2)$. Since
$Q(0)=0$, this proves the claim. The argument concerns the leading
functional and the stated line only.

These are written proofs with exact checks. The linked Lean results
in [the experiment](SURVEY.md) specify the implications used. No new
machine-checked proof of the Fisher calculation is claimed.
