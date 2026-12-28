# Can repeated readout keep the reference?

**Janus Normals · proposed question choice · 1 and 2a.** This is a calculation on the [retained input](RETAIN.md) comparison. The repeated experiment has not been run on a settled sphere. The final law remains open.

Home 0 read a direction $u$ from 8. Its second signed direction $r$ has mean $u/3$ at fixed $u$. Its last question comes from 8. Can the next signed direction have that same mean, without asking only along the axis? The answer depends on what 8 knows before it asks.

## 2a · The obstruction with independent questions

Fix $u$. Keep the measured positive turn $F_u$ and the ordinary probe. Given $r$ and the next line $q$, the signed direction $t=wq$ has mean $qq^\mathsf T F_u r$. If the question is independent of $r$ and the fresh probe has its specified conditional distribution, preserving the mean would require

$$
1= \mathbb E[(u\cdot q)^2].
$$

Thus every question must be parallel to $u$. The two possible senses of the turn and the identity then give identical verdict probabilities. The argument allows arbitrary distributions of independent questions. For uniform lines the mean after readout is $u/9$, as in the actual service.

## Can feedback hide in a uniform question histogram?

Allow a fixed conditional distribution of the next line given $u,r$. Assume covariance under rotations around $u$ that preserve the twelve ports. Keep fresh answer probes and repeat the same policy with $t$ replacing $r$. Require both the mean signed direction $u/3$ and uniform marginal question lines after each of two successive reads. Maximize the fraction $\epsilon$ of requests that can be drawn uniformly without knowing $r$ in a mixture with a second policy. Equivalently, every conditional line probability must be at least $m=\epsilon/6$.

**The maximum independent fraction is $(279-120\sqrt5)/649$, about 1.64 percent.** At the optimum, a questioner with no prior information about $r$ must be able to receive at least six different messages in a one-way protocol using private randomness. This bounds the alphabet size, not the information in bits averaged over trials.

### Why two reads suffice

Write $d=1/\sqrt5$ and $z=u\cdot r$. The initial line is uniform. At every successful step the next signed direction has a uniform line as well. A rotation symmetric distribution with this line marginal and mean $u/3$ is determined by one number $a$, the probability of $+u$ minus that of $-u$. In order $+1,-1,+d,-d$ the four probabilities are

$$
\frac12\left(\frac16+a,\frac16-a,\frac56+(1/3-a)/d,\frac56-(1/3-a)/d\right).
$$

The initial distribution has $a=1/6$. If $m>0$ the first read gives positive probability to $-u$ from the oblique inputs. The second input distribution therefore has another $a$. The conditions on the next axial line probability and mean projection are affine in $a$. Passing at two distinct points makes them hold on this entire segment. Symmetry gives the other four equalities between the oblique line probabilities and zero mean transverse direction. This proves persistence of the specified moments under repetition. It does not prove that the directions retain a particular signal.

### A bound from one of the four inputs

Write $g_z$ for the conditional probability of an axial question and $s_z$ for the next mean projection. Put $g_{\pm1}=A\pm G$. Requiring axial probability $1/6$ throughout the segment gives

$$
g_{\pm d}=B\pm dG,\qquad B=(1-A-2G)/5.
$$

On axial inputs $s_{\pm1}=4G/5\pm H$ with $H=(1+4A)/5$, since oblique lines give squared projection $1/5$. Keeping mean projection $1/3$ throughout then gives

$$
s_{\pm d}=L\pm dH,\qquad L=(2-2H-4G/5)/5 .
$$

For $z=d$ orient all five oblique questions toward $u$. After the positive turn their projections on $F_u r$ sum to 1. The two nearest questions have the largest value $e=(2+\sqrt5)/5$. Give every oblique line its minimum $m$, then spend the remaining oblique probability on those two. Hence

$$
0\le D=d\left[g_d+e(1-g_d)+m(1-5e)\right]-L-dH.
$$

This affine expression decreases in $A$, with slope $(45-23\sqrt5)/125$. Since $g_{-1}\ge m$, replace $A$ by its lower bound $G+m$. The resulting slope in $G$ is $(90-34\sqrt5)/125>0$. From $g_{-d}\ge m$ we have $G\le(1-6m)/(3+\sqrt5)$. Substitution gives

$$
0\le D\le \frac{18-8\sqrt5-(148-48\sqrt5)m}{25}.
$$

This yields the stated maximum. Each of the three bounds must be tight there.

### A policy attaining it

Use $m$ at equality, $G=(1-6m)/(3+\sqrt5)$ and $A=G+m$. On each row assign $g_z$ to the axial line.

* For $z=\pm1$ share the remainder equally across the five oblique lines.
* For $z=d$ give each oblique line $m$ and divide the rest equally between the two maximizing lines.
* For $z=-d$, $g_z=m$. Start with $m$ on each line. Of the remaining $1-6m$, send a fraction $f$ to the unique maximizing oblique line and spread the rest equally on the five oblique lines. The maximum oblique projection on $F_u r$ is $3/5$ and the mean is $-1/5$. Thus
$$
 f=\frac{5}{4(1-6m)}\left(\frac{L-dH}{d}+m+\frac{1-m}{5}\right).
$$
It lies between 0.459 and 0.460. These prescriptions attain both required moments with positive probability on every line. The independent settings in the [existing experiment](RETAIN.md) assign probability $1/6$ to every line at every input and violate this bound. A marginal count alone would miss the difference.

## 1 · What must a questioner learn?

At equality, consider the five inputs with $z=d$. Their conditional oblique probabilities are a common floor plus a fixed positive mass divided between adjacent lines. The two maximizing lines may receive unequal shares. By covariance their rows are cyclic shifts of the same pair of weights. The five oblique columns have rank five on these rows. On each nonconstant Fourier mode the relevant multiplier is proportional to $\lambda+(1-\lambda)\zeta$ for a fifth root of unity $\zeta$ and share $\lambda\in[0,1]$. It cannot vanish since $-1$ is absent. The constant mode is positive.

All five full rows have the same axial probability $g_d$. The row at $z=-d$ has axial probability $m\ne g_d$. A linear combination of the five rows giving another normalized row would have coefficients summing to one. Hence this sixth row is independent. A private-randomness protocol with one message and no other correlation at fixed $u$ factors the conditional table through its message alphabet. Its rank is at most that alphabet size. Sending the chosen line achieves six. This bound allows no shared random seed or request correlated with $r$ before the message.

A full experiment must put the information in the questioner's hands before the question. The prefix now delivered after the verdict includes $r$. Moving its delivery earlier is one possible change to test. Using a hidden middle page in the questioner would invalidate the comparison. The private probe must be drawn for the question actually asked. The adaptive predictions would test feedback, with no inference of elapsed time or a freely running clock.

## A persistent reference can lose the signal

Fix $u$ and allow the memory to keep only the current signed direction besides $u$. For any two current directions the two transition probabilities for a given next signed direction $v$ are bounded below by $m(1+v\cdot x)/2$ and $m(1+v\cdot y)/2$ with unit vectors $x,y$ after the turns. Sum the smaller of the two lower bounds over the twelve directions. The overlap is at least

$
6m-\frac m4\sum_v |v\cdot(x-y)|\ge 6m(1-1/\sqrt3).
$

The last step uses the second moment $I/3$ and $|x-y|\le2$. Thus the total variation distance between any two initial distributions contracts by at least this fraction at each read. Couple the common mass first, then apply the overlap bound to the remaining pairs. No nonzero signal in the current direction alone can survive arbitrarily many such reads. The saved axis and the full history are excluded from this statement.

[Calculation](feedback.py) · [Independent optimization and checks](test_feedback.py)
