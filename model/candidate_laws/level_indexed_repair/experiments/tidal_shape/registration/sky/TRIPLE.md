# How much energy do three different readings require?

**2a · A sharp bound on an observer's clock.** Ask a fixed instrument the same question on three occasions. Suppose the answers are certain and all different. For autonomous quantum evolution, if the two intervening durations are a and b, then
$$
 \boxed{\bar E(a+b)\ \ge\ 4\pi\hbar/3.}
$$
Here $\bar E$ is the mean excitation above the lower spectral bound in the observer's time units. Equality is attainable and requires $a=b$. This result needs no dates between the readings. It applies to the [enclosed readings at 10 and 3](MASS.md) **if** their physical detector satisfies the assumptions below.

## What has to repeat

Use a time-independent generator H with its lower bound subtracted, one preparation and one measurement with fixed effects. Read independently stopped copies at the three elapsed times or establish that the actual reads preserve the required unperturbed marginals. Include any internal clock and control in the generator. An input that changes the apparatus from outside between readings can pay for the change. Three entries in a record alone establish no excitation bound.

Certain different outputs have orthogonal supports. The effect for one answer acts as identity on its certain inputs and as zero on inputs certain to give another answer. This also makes the corresponding purifications orthogonal. Set
$$
 X=(a+b)H/(2\hbar),\qquad d=|a-b|/(a+b),\qquad f(t)=\langle e^{itX}\rangle .
$$
Autonomy gives $f(1-d)=f(1+d)=f(2)=0$ from the three pairwise comparisons. For $d>1/4$ the [two-reading bound](../../../../openRSI/phase_marks/ENERGY.md) on the shorter gap gives $\bar E(a+b)/\hbar\ge\pi/(1-d)>4\pi/3$.

## A lower bound that survives unequal gaps

Let
$$
 \begin{aligned}
 p(x)&=2\pi/3+L(x)+D\cos 2x+J\sin 2x,\qquad L(x)=A\cos x+B\sin x,\\
 A&=-4\pi/9,\quad D=A/2,\quad
 B=-2/3-4\pi/(9\sqrt3),\quad J=-2/3+2\pi/(9\sqrt3).
 \end{aligned}
$$
First $h(x)=x-p(x)\ge0$ for $x\ge0$. Indeed h vanishes at $0,2\pi/3,4\pi/3$. Its derivative starts at 3 and vanishes at the latter two contacts. Rolle's theorem gives a further zero strictly between each pair of contacts. A nonzero trigonometric polynomial of degree two has at most four zeros per turn with multiplicity, by multiplying by $e^{2ix}$ and counting roots of a polynomial of degree four. So these four roots of the derivative are simple. Its alternating signs give the claim on the first turn. Each further turn adds $2\pi$ to h.

For $0\le d\le1/4$ let $\phi=\pi-\arctan(A/B)$ be the first positive zero of L. Since $|B|>|A|$, we have $3\pi/4<\phi<\pi$. In p replace L by
$$
 L(x)\,\frac{\cos(d(x-\phi/2))}{\cos(d\phi/2)} .
$$
Call the new function $p_d$. The factor is at least one up to $\phi$, where L is nonpositive, and at most one from $\phi$ to $\phi+\pi$, where L is nonnegative. Thus $p_d\le p$ there. Beyond that interval,
$$
 p_d\le 2\pi/3+\frac{\sqrt{A^2+B^2}}{\cos(\pi/8)}+\sqrt{D^2+J^2}
 <2.1+2.1/0.92+0.76<7\pi/4<\phi+\pi .
$$
The numerical inequalities follow by squaring with $3.14<\pi<22/7$ and $1.732<\sqrt3<1.733$. This proves $p_d(x)\le x$ everywhere on the excitation spectrum.

The product-to-sum identities leave only the constant and frequencies $1-d,1+d,2$. Averaging gives $\langle X\rangle\ge2\pi/3$. For positive d the two nonzero contacts become strict inequalities. A distribution supported at zero cannot give the required zeros of f. At equal gaps use three equally weighted eigenvalues $0,2\pi/3,4\pi/3$ of X in a pure superposition. Its three successive states form an orthonormal basis. Measuring in that basis attains equality.

**Control.** An equal superposition with just $0,\pi$ at equal gaps gives two orthogonal states then the first again. The product is $\pi\hbar$, below the triple bound. A detector merging two of the destinations must be assessed separately.

## A run of three repeating labels

Here is a useful consequence of the independent [bound for two distinct zeros](../../../../openRSI/phase_marks/QUARTERS.md#two-distinct-zeros). With k consecutive gaps, $k\ge2$, suppose **every** three consecutive readings have three different certain labels. For the duration T from first to last,
$
 \bar E T/\hbar\ge 2\pi k/3 .
$
Even a surplus of at most $16/3-5\pi/3$ above this minimum forces **all k gaps equal**. This is a statement about the same autonomous detector over the entire run.

For equal spacing the triple inequality on the first two gaps applies to every pair. The three-level example repeats and attains equality for the cycle. If two adjacent gaps differ, their combined cost is strictly above $16/3$ by the linked result. Pair the remaining gaps on each side, leaving at most two singletons. Each pair costs at least $4\pi/3$, each singleton at least $\pi/2$. The excess above $2\pi k/3$ is then strictly greater than
$
 16/3-4\pi/3-2(\,2\pi/3-\pi/2\,)=16/3-5\pi/3>0 .
$
Every nonuniform run has such a neighbouring pair. The rigidity uses exact zeros. For noisy data use disjoint pairs of gaps and a leftover single gap with errors as below.

## A conservative tolerance

If the three overlap magnitudes are bounded by η, replace $2\pi/3$ in the mean X bound for $d\le1/4$ by
$$
 2\pi/3-\eta(2.1/0.92+0.76).
$$
For $d>1/4$ the two-reading scalar inequality gives $\langle X\rangle\ge(\pi/2-\eta\sqrt{1+\pi^2/4})/(1-d)$ when its numerator is positive. Take the weaker bound over admissible gaps and truncate at zero. A common instrument with wrong-answer probability at most ε at each time gives $\eta\le2\sqrt\epsilon$ by splitting the overlap into one answer and its complement and applying Cauchy's inequality. This requires a bound on the probabilities, beyond the list of answers that occurred.
