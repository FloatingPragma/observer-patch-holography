# Five certain readings with four unknown durations

**2a and 2b · OW-03 and OW-30 calibration.** On fresh copies U attempts two payments without extra funds. If the five counts are **2, 0, 1, 0, 2** then the minimum mean excitation energy E forces four equal intervals. Any unequal spacing requires $ET/\alpha>19/2$. A further test at one eighth of the total duration T on U's clock predicts all three probabilities at minimum energy.

## What the readings imply

Suppose one fixed passive detector on copies of one autonomously evolving preparation predicts `2,0,1,0,2` with certainty at times $0<a<s<c<1$, including the endpoints 0 and 1. Put $X=(H-E_0)T/\alpha$, where $T$ is the total measured duration, $\alpha$ is the action unit, and $E_0$ bounds the Hamiltonian below. Write $m=\langle X\rangle$. Then

$$
 m\ge3\pi.
$$

Equality forces four equal durations. No equal sampling times, bound on dimension, or return of the physical preparation is needed as input.

Use one time-independent Hamiltonian and one three-outcome measurement, including all timing and control degrees of freedom. The copies agree with the untested release up to each cut. An external drive, a change of question or a distribution of dates can evade the inference. A one-grant [difference in work](ENERGY.md) does not fix the absolute excitation $m=ET/\alpha$ of the working blank.

Distinct certain outcomes have orthogonal supports. Thus $f(t)=\langle e^{-itX}\rangle$ vanishes at all four successive gaps and at $s,1-s$. This also applies to a mixed state by purification. The [finite-word mean bound](PERIOD.md#a-finite-word-fixes-three-minima) gives $mt\ge\pi(1-1/p)$ whenever $f(jt)=0$ for $1\le j<p$.

If two gaps differ, let $l<h$ be the two shortest distinct lengths. The two-zero bound below gives $m(l+h)>16/3$.

* If l occurs once or twice, $l+h\le1/2$, so $m>32/3$.
* If l occurs three times, either $s$ or $1-s$ equals $2l$. Thus $f(l)=f(2l)=0$. The case $p=3$ gives $ml\ge2\pi/3$. Adding gives $m=m(l+h)+2ml>(16+4\pi)/3>19/2$.

For $m\le19/2$ the gaps must all equal $1/4$. Then $f(1/4)=f(1/2)=f(3/4)=0$. Apply $p=4$. Uniform spectral weights at $0,2\pi,4\pi,6\pi$ and the four Fourier phase vectors labelled $2,0,1,0$ attain the bound. The first vector returns after four advances.

## Predictions between the readings

At equality the [finite word theorem](PERIOD.md) forces exactly the displayed spectral measure. In a purification the four quarter translates are orthonormal and span the orbit even with degenerate energies. The effects on these vectors are fixed by the certain labels. The quantum measurement rule gives at fractional date t
$
 p_2(t)=\left|\tfrac14\sum_{j=0}^3 e^{-2\pi ijt}\right|^2 ,
 \qquad p_1(t)=p_2(t-1/2),\qquad p_0(t)=1-p_2(t)-p_1(t).
$
At $T/8$ U must record 2, 1 and 0 jobs with probabilities $(2+\sqrt2)/8,(2-\sqrt2)/8,1/2$ respectively. This conclusion uses the quantum rule. It leaves the update after testing and the response to a different intervention open. A classical program can store the five labels without predicting this distribution.

Use an independent pilot from P whose three first arrivals match U's first, middle and last tests up to a common wait. Check the matches explicitly, even if a different payer triggers the middle test. Suppose P measures equal emission gaps. A calibration with $m\le19/2$ predicts equal first-arrival intervals at U. Equivalently the integrals of inverse received-to-emitted frequency ratio over the two emission intervals agree. The clock origins cancel. Measure the frequency curve or bound its variation between samples. Three point samples alone do not determine the integrals.

On the positive linear tail of the [supported plane](../clock/returns/SWEEP.md) the ratio is $1+A e^{-bx}$ in P's proper emission coordinate x. For $A,b>0$ the second integral is strictly larger. This excludes the conjunction of that tail, the matched pilots, equal emission gaps, equal waits and the stated low energy. A constant ratio passes. Variable waits must have a second difference cancelling the difference of the integrals. Only the formula transfers. This preparation needs its own pilots, support, source and energy calibration.

## Two distinct zeros

If $f(l)=f(h)=0$ for $0<l<h$, then $m(l+h)>16/3$. Indeed, put $r=(h-l)/(h+l)$. For $r>5/12$, the single-gap bound gives $m(l+h)\ge\pi/(1-r)>12\pi/7>16/3$. This also gives a test on three distinct answers. Equal gaps give the sharp minimum $4\pi/3$ on their total span by the three-phase theorem. Any unequal split costs strictly more than $16/3$ by the two-zero bound.

For $0<r\le5/12$ and each spectral value write $x=X(h+l)/2$ and $y=X(h-l)/2=rx$. Put $S(y)=\sin(y)/y$, continuously extended at zero. We claim
$$
 D(x,y)=x-\frac83+
 \left(\frac{11}4\cos x+\frac32\sin x\right)\cos y
 -\frac45 x\cos x\,S(y)>0
 \quad (x\ge0,\ 0\le y\le5x/12).
$$

The first two products of trigonometric functions average to zero by $f(l)=f(h)=0$. The last does too, since $2r x\cos x S(y)=\sin(x+y)-\sin(x-y)$. This proves the two-zero bound. Division by r works for every positive r and the integrand $x\cos x\,S(y)$ stays bounded by x in magnitude. At coincidence the additional equation is lost. With noisy readings the division can amplify errors arbitrarily. The strict energy gap uses exact answers.

## A finite certificate of positivity

Write $g(x)=11\cos(x)/4+3\sin(x)/2$, so $|g|,|g'|,|g''|<16/5$. For $x\ge30$ we have $D\ge x/5-8/3-16/5>0$. For $0\le x\le30$, use $S(y)=\int_0^1\cos(ty)\,dt$. Its derivatives through order two are bounded by $1,1/2,1/3$ respectively. Hence $|D_{xx}|<29, |D_{xy}|<16, |D_{yy}|<12$.

Triangulate with vertices $(12i/200,5j/200)$ for $0\le j\le i\le500$, splitting the cells along the rising diagonal. The interpolation error is at most
$$
 \frac{29\cdot144+2\cdot16\cdot60+12\cdot25}{8\cdot200^2}<0.02.
$$
Indeed a point is a barycentric average of triangle vertices. Taylor expansion at that point cancels first derivatives. The coordinate variances are at most $1/4$ times the squared coordinate widths, and the mean absolute cross term is bounded by the geometric mean of the variances.

The [integer checker](quarters.py) evaluates all 125,751 vertices. Each trigonometric value uses its polynomial through degree 132, with error at most $30^{133}/133!<10^{-6}$, also valid for S by integration. The denominator $200^{132}133!$ makes every term exact before a final round down to a millionth. Each factor's error is below $2\cdot10^{-6}$, so each product's error is below $5\cdot10^{-6}$. The sum of absolute coefficients is below 29. The computed minimum exceeds $1/25$, while rounding and interpolation together cost less than $0.021$.

Run **python3 -IBS quarters.py** to check the certificate.
