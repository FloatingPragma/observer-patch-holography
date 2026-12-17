# The negative mark and its two clocks

[Plan and pins](PLAN.md) · [Preparation](source.py) ·
[Release and joint counts](experiment.py) · [Reader](reader.py) ·
[Checks](test_gap.py) · [Electric calibration](work.py)

## How the receivers prepare the line

Use the [registered openings](PLAN.md). On Level 202 start at
1600534774. The next home is 1600534780. The line ends at
1600534558. Reverse the [seven receipt histories](../line.py)
together. With each history set aside, the other six give the
same unit increments toward the original launch, and recover the
held increments. This checks an already selected line. It supplies
no incidence rate for new lines.

On Level 4 start at 3584. On shortest paths to 492 minimize the
number of even interior sites lacking an outlet, breaking ties by
the address sequence. The minimum is zero. Keep the 80 homes of
that path. The [counts](counts.json) give both address lists,
the preparations, contact orders and later releases on prefixes.
A prefix ends by holding its exterior fixed. Each step on this
ruler is a journal range along the path. The two spheres have no
assumed common proper length or duration.

**Zero fields.** Number the homes from zero. Start positive singles
at zero and at the odd sites except the last. Use neutral singles at
the other sites and outlets. Start a vacancy next to a double on the
spare branch of zero, with the strict contact served before the vacancy's
other contact. This puts a single at both places. Keep the sign of the
electric change that gives the negative on the branch toward zero.
It occurs on half the attempts. All other primary comparisons have
equal loads. These are supplied loads, enrollments and an extra
measurement of the strict link on copies.

Move each odd positive one site to the right, then into the spare
of that even site. Move the first positive the entire length and
park it beyond the last site. Bring the strict negative along the
branch to zero. A move consists of two isolated visits, accepting
only when the destination sees the required charge. The contact
order of the primary is unchanged. For activation after the primary
the contacts used in each isolated transfer are supplied.

For a positive crossing a neutral to the right, the oriented link
loses one unit. Thus the line now reads −1, −2, −1, −2, and so
on. Moving the negative to site $j$ adds three units on each earlier
link. The second launch takes it to site 3. The other sites still
hold neutral singles. The sign of the charge and the contrast with
the background now agree. [Checks](test_gap.py) verify charge minus
outward divergence at **every** home. For successive preparation
successes $p_i$ in the record, the weight lost at step $j$ is
$(1-p_j)\prod_{i<j}p_i$. No acceptance depends on any later motion.

## What H and Y time

| Line | First home | H | Y | Attached to |
|---|---:|---:|---:|---:|
| World | 1600534774 | 1600534769 | 1600534746 | 1600534780 |
| Level 4 | 3584 | 3586 | 3598 | 3587 |

At H a positive single starts beside a neutral at Y with a zero
link. Keep the attachment field in the release and leave its
exchange off. Take one HY pulse before running the free line
and a second after it. P in the [park test](SPECTRUM.md) is a
different home. All line contacts remain in sealed order. One
list gives one service to each contact, with $b$ comparisons
including waits on each home journal. The observations identify
the list by service and the elapsed phase by charge interference.

The price of the two HY alternatives differs by $1/108$ on every
matching. Neither exchange on the line can change it. Conversely
the charge pulse cannot change the line fields. The joint generator
on this block is a sum on separate factors, including every idle
electric price. The [Collider](../line.mjs) verifies this factorization
on both charge alternatives and every active line column. The
[ten-home check](test_gap.py) restricts the whole orbit, including
the inactive connecting link. The [pulse formula](../../../raytensor/clockpath/README.md)
therefore gives, at stop $l$,

$$
 P_Y(l)=4a(1-a)\cos^2[(\phi+l\Theta)/2].
$$

Here $a$ is the measured one-pulse transfer probability. The reader
uses the open window and the window through 16 services to recover
$\phi$ and the advance $\Theta$. The calibrated angles are in
$(0,\pi)$ since $b\le7$ and the field difference is one squared
unit. The inference takes the increasing branch. Independent timing
and location are tested on the same terminal copies. The longest
stops pass through phase wraps.

## Exact reduction for every sealed order

Measure energies in generator units. Relative to the field energy
at zero, the diagonal price is zero at even homes and $2u$ at odd
homes. Indeed crossing the next link changes its squared reading
by $+3$ or $-3$. Hence $u=1/72$. Remove the constant midpoint.
Write $g=\pi/4$, $w=\sqrt{g^2+u^2}$ and

$$
 t=g\sin(w)/w,\quad r=\sqrt{1-t^2},\quad
 \alpha=\arctan(u\tan(w)/w),\quad h=(b-2)u+2\alpha .
$$

At site $j$ let $\sigma=(-1)^j$. The active two-site block, apart
from $e^{-ig}$, has diagonal $r e^{i\sigma\alpha}$ and off-diagonal
$it$. This follows by exponentiating the traceless matrix with
diagonal $-\sigma u$ and off-diagonal $-g$. Split the diagonal
phase equally around the symmetric rotation with diagonal $r$
and off-diagonal $it$. The two phases on a hop cancel. An idle
site receives $e^{i\sigma u}$.

Move every diagonal to the input of the list. This conjugates each
rotation by a diagonal, giving opposite phases to its two hops.
Choose a phase at the first home, then at the next so as to remove
the phase of the first hop, and continue. There is only one rotation
per edge and no cycle, so all hop phases disappear together by
diagonal conjugation. This preserves every sharp transition probability
at every list count. Removing the common exchange phase $e^{-2ig}$
leaves an input diagonal with angles

$$
 \theta_j=\sigma h\ \text{in the interior},\qquad
 \theta_j=g+\sigma(h+u-\alpha)\ \text{at either end}.
$$

The rotations still occur in the actual order. Their order matters
for motion. For the spectrum and local returns one may also replace
their order by even edges followed by odd edges while fixing the
same diagonal. To see this, cycle a first rotation to the end and
again collect the diagonal and remove hop phases. In a periodic
eigenstate the total weight on one side of the rotated edge returns
to its initial value. That rotation alone can transfer weight
across the cut. Thus it preserves the two incident site weights,
including for each choice of basis in a degenerate eigenspace.
All diagonal spectral measures survive the cycling. Cyclic moves
and disjoint commutations connect the orders by the
[path argument](../SPECTRUM.md). This argument keeps $b$ fixed.
The tests exhaust all 120 orders on six homes.

## From three local readings to held motion

Write $a_0=r^2$ and let $P_j(l)$ be the return probability after $l$
lists from a sharp launch at $j$. Multiplying the first two lists
in the even-odd representation gives

$$
 P_0(1)=a_0,\qquad
 P_3(2)=|r^4e^{-2ih}-2r^2t^2|^2,\qquad
 P_0(2)=|r^2e^{2i\theta_0}-rt^2e^{i(\theta_0-h)}|^2.
$$

At an interior home there are two excursions besides staying put.
At the boundary there is only one. Recover $\cos(2h)$ and
$\cos(\theta_0+h)$ from the two squared moduli. Take $0<h<\pi/2$
and $0<\theta_0+h<\pi$, fixed by the oriented fields and contact
bounds, including the stronger comparison profile. The neutral
first return gives $g$ on $(0,\pi/2)$. The opposite end has angle
$2g-\theta_0$. This recovers the finite period operator up to the
irrelevant diagonal conjugation and common phase.

Apply this operator in sealed order. Each matched set is a direct
sum of rotations. A change of mixing angle by at most $x$ changes
its operator norm by at most $x$. An input phase uncertainty $y$
contributes at most the largest $y$. Thus at stop $l$ the error of
any event probability is at most $l(bx+y)$ by telescoping and
the pure-state trace distance bound. The code adds $10^{-10}$
per list for numerical evaluation. For the two launch sites it
checks the return, arrival in the second half, Y, and both joint
events with Y. The Y count at 16 on launch zero is a calibration.

## Periodic interior

Continue the **interior recurrence** with a two-site cell. In the
even-odd representation its matrix is the product of two rotations
and the diagonal with phases $\pm h$. The second rotation has hop
phases $\exp(\pm ik)$ for cell momentum $k$. The determinant is
one and half the trace is $r^2\cos h-t^2\cos k$. Write $k=\pi+2q$.
Cayley–Hamilton gives the scalar second-order recurrence for each
component. For eigenphases $\pm\omega$,

$$
 4\sin^2(\omega/2)=4r^2\sin^2(h/2)+4t^2\sin^2 q .
$$

Consequently the interior half gap and small-$q$ coefficients are

$$
 \mu=2\arcsin(r\sin(h/2)),\quad
 v_*^2=4t^2\mu/\sin\mu,\quad
 \frac{m_*}{\hbar}=\frac{\Theta\sin\mu}{4t^2}.
$$

The speed coefficient is in homes per list squared. Divide its
square root by $\Theta$ for homes per charge radian. The last
formula is the inverse curvature of $\omega(q)/\Theta$ at zero,
in charge radians per home squared. Frequencies are relative to
the middle of the two bands and $q$ is a modulation about a
**nonzero** lattice momentum. The [separate survey](SPECTRUM.md)
tests this description without using a wavelength quantization rule.

## Does the frequency give the measured action?

[Isolated contact counts](work.json) on the H,Y pair and on each
orientation of the price change give $w$ from
$P(2)/(4P(1))=\cos^2 w$, then $g=w\sqrt{P(1)}/\sin w$ and
$|u|=\sqrt{w^2-g^2}$. The 1025th reading is held. The electric
charge clock has $u=1/216$. The line contacts give a price change
$|\Delta W|=3/18$ and the [reader](work.py) infers
$|\Delta W|/(2|u|)=6.0000\pm0.0006$. The signs come from the
measured links. These measurements independently predict the gap.

A phase advance and the action accumulated along a mode need not
agree for successive noncommuting gates. For a list of generators
$H_j$ differentiate the product of $\exp(-ixH_j)$ at $x=1$.
Taking the expectation of $iU^\dagger U'$ in an eigenvector gives
the derivative of its eigenangle in the convention $e^{-i\omega}$.
The product rule expresses the same quantity as the sum of the
expectations of $H_j$ in that vector just before each step.
This computes a derivative at the registered law. No gate strength
is varied in the experiment.

For the periodic comparison take even and odd matchings followed
by $b-2$ idle prices. Before removing hop phases its edge is at
$k=\pi+(b-2)u$ since the trace contains
$-t^2\cos(k-(b-2)u)$. The momentum derivative vanishes there.
Scaling $g,u$ together therefore gives the half difference of
the accumulated actions as
$$
 \mu'=\frac{2r'\sin(h/2)+rh'\cos(h/2)}{\cos(\mu/2)},\qquad
 r'=-tg\cos w/r,\qquad h'=(b-2)u+2u/r^2 .
$$
The [independent calculation](test_work.py) sums the expectation
at each comparison in both modes. At $b=7$ the frequency
conversion gives $0.063513\pm0.000012$ in electric work units
per comparison. The half difference of mean prices gives
$0.025815\pm0.000014$. Both are implications for the periodic
extension. This excludes identifying those two quantities in
that extension. It leaves the work of preparing the field and
driving the apparatus outside this accounting.
