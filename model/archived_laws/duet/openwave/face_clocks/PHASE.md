# Reading a phase from the loss of returns

Duet L0 · 1 and 2a · OW-03 and OW-30 · 22 December 2026

**The phase on a ready answer is .0625 radians even when the interior
answers are withheld.** An observer counts how many questions 6
received between two face contacts. Observer 15 reports the result
of an immediate cancellation. Comparing two placements of one
competing absorber separates the ready response from the wait and
hold responses. The same calculation predicts the independent
[clock totals](forecast.json).

[Code](phase.py) · [All 888 joint probabilities and predictions](phase.json)
· [Direct single-answer test](../second_visit/FILTERS.md).
Run from the repository root

~~~sh
python -B -m model.candidate_laws.duet.openwave.face_clocks.phase
~~~

## What 6 and 15 compare

Use a double or a vacancy at 0, with the opposite sign at 1, 4,
15 and either 16 (near) or 12 (far). All other loads are single.
Start 0 on the sharp ground ray, the other hands on upper ray 4,
all seams blank, prices 3.5 at 0 and 6 and 3 elsewhere. Condition
on the [same launch](../second_visit/README.md) to 6 with phase
label 4 at the new single and all work outcomes included.

Require the next question at 6 to be face 5, shared by 0, 1, 5, 6
and 15. Require that face again before departure from 6. Keep both
markers regardless of the answers. Record the number $n$ of intervening
questions on 6's own journal, including every refusal and hold.
Require the very next question at 6 after the second marker to
cancel the sign at 15. The reported data consist of the two load
settings at this final event and the phase tag of 15 grouped into
{0,3}, {1}, {2} at each setting. Sum both work reports and the other
tag. **The denominator is all conditional launches.** Every miss
contributes zero. No relative order of disjoint questions is used.

Withhold all interior settings and answers and both marker answers.
The six terminal frequencies in setting order give one column per
length. The two distant placements supply distinct loss rates.
Neither placement changes the initial hand or terminal analyzer.

## The finite response

Before departure all prices are 3. The one marked seam cannot pay a
face. At 6 an approved 0–6 load contact can hold or refund. Both
6–15 settings cancel. Both 6–16 settings cancel in the near arm and
lack funding in the far arm. All other approvals preserve the sign
and upper peer scores. The calculation classifies all 180 settings.

The ground ray and the excited direction reached by the launch
span an invariant plane at 6. Its two populations and complex
coherence give four real linear coordinates. Use $R,W$ for the
maps on these coordinates for ready and wait, retaining their
probabilities, and $H_s$ for the hold rotation of sign $s$.
Every peer has upper readiness $d$. Among questions touching 6
the marker share is $f=25/165$ and a specified load setting with
ready peer has weight $\eta=13d/165$. For $N=6$ near or $4$ far,
the surviving transfer by one interior question is

$$
K_{s,N}=(1-f)W+(1-f-N\eta)R+\eta H_s R.
$$

The count $N$ includes one hold and $N-1$ exits. The ready loss
depends on the material response, so normalizing each length by
its own survival probability would spoil this identity.

Let $x_s$ include the start filter $R+W$ summed over the marker
answers. Let $L$ include the summed end filter, strict admission,
terminal turn and detector. For the first four scores

$$
y_{s,N,n}=f^2 L K_{s,N}^{n}x_s .
$$

The detector basis is common even across signs. The launch turns
generate the same active plane, the ready and wait filters are
unchanged, the 6–15 seam is blank and the two strict settings have
fixed turns. The upper partner makes the strict sign gate scalar
on this input. The verifier checks lengths zero and one separately
through the sequential comparator, summing both marker replies at
6, work and every surviving local response class.

## Recovery without an interior mark

Use columns $n=0,8,16,24$ and their successors. The successor
matrix times the inverse of the first matrix gives $L K L^{-1}$.
The four columns have full numerical rank in each panel. Column
scales applied to both matrices improve conditioning. From here
all operators are in detector coordinates.

Fit only near doubles, near vacancies and far doubles. Subtract
the two double transfers,

$$
\Delta=K_{+,4}-K_{+,6}=2\eta R .
$$

The two real roots are .1275532 and .1357797. The other roots
are $.1313452\pm .0082198i$. Their angle gives the magnitude of
the phase step and their modulus equals the geometric mean of
the two real roots. This is unit coherence retention **relative
to the two admitted populations**. The overall signal decays.
The log ratio of the real roots independently gives .0625.

To check the sign, let $K_+,K_-$ denote the two near transfers.
The opposite holds obey $H_-=H_+^{-1}$. Thus

$$
M=(K_+-K_-)\Delta^{-1}=(H_+-H_-)/2 .
$$

Its nonzero roots are $\pm i\sin\tau$ with $\sin\tau=.5$. On
the plane's three varying coordinates this is the antisymmetric
part of a rotation in the original frame. Thus the mean of the
two rotations is $B=I+M^2/(1+\cos\tau)$. Resolve the two choices
of cosine by requiring $Z=(K_++K_--B\Delta)/2$ to be diagonal
in the eigenbasis of $\Delta$. The positive cosine works within
$10^{-8}$ and the negative one leaves an off-diagonal term of .099.

The ground population entry of $B$ is
$1-(1-u^2)(1-\cos\tau)/2$, giving $|u|=.20$.
Here $u$ is twice the hold projector's ground weight minus one.
Use the port convention that the double turns positively and that
weight is below half, giving $u=-.20$. For complex root $c$ of
$\Delta$ and ground-to-excited phase $\omega$,

$$
\operatorname{tr}(K_+-K_-)=-2|c|u\sin\tau\sin\omega .
$$

This follows by expanding the squared modulus of the trace of
the hold pulse times the ready amplitude filter on the active
plane. The imaginary part of the product of its two diagonal
pulse entries, conjugating the second, is $u\sin\tau$. The
result is $+.0625$ modulo a turn in this orientation. Reversing
the phase convention conjugates the result.

### Separating the wait and the loss rate

Write $Z=(1-f)W+b\Delta$, with $b=(1-f-N\eta)/(2\eta)$.
In the same eigenbasis let $p,q,c$ stand for the two real roots
and one complex root of $\Delta$, and $a,t,w$ for the corresponding
entries of $Z$. The complementary two-score filters imply

$$
a=1-f-Np/2,\qquad t=1-f-Nq/2 .
$$

These two points give $f=.1515152$ and $N=6$. A single diagonal
wait filter has coherence modulus equal to the geometric mean
of its population weights. Consequently

$$
|w-bc|^2=(a-bp)(t-bq).
$$

The quadratic coefficients cancel because $|c|^2=pq$. The
remaining coefficient has magnitude .0008223. This gives
$\eta=(1-f)/(2b+N)=.0769293$, wait angle zero, and ready rates
$p/(2\eta)=.8290291$ and $q/(2\eta)=.8824969$. Using the supplied
load offer share $13/165$ gives upper readiness .9764098. The
inverse assumes one hold and two extra equal cancellation settings
and a common detector. It does not fit a clock to the interior
answers. The angle and the logarithmic price slope share a
coefficient in the declared law.

## Held scores and the five clocks

Predict the whole far-vacancy transfer as $K_-+\Delta$.
Use its initial column from the near vacancy. Calibrate the two
additional terminal scores on the near double alone. All six
scores agree through length 36 for all four panels to relative
error below $10^{-8}$. For example, the far-vacancy setting-1
tag-1 probability at length 12 is $5.73020\times10^{-7}$ per
launch. All panels had been seen during the conditioning check.
This is a withheld algebraic reconstruction on calculated
probabilities, with no fresh draws.

An additional identity removes the terminal measurement. Let
$\ell=(1,1,1,0)$ sum all tags of setting 0 and let
$T=2\ell\Delta^{-1}$. Then $T y_n$ is the joint probability
per launch of both markers at length $n$ **without** requiring
the final cancellation. Indeed summing the tags reads $\eta$
times the ready probability, unchanged by the summed end filter.
Right multiplication by $2\Delta^{-1}$ removes this factor and
the filter in the common detector coordinates. In particular
$T y_0=f^2$.

Put $x=y_0/f^2$. For the first-face ready and wait cohorts replace
$x$ by $R(R+W)^{-1}x$ and $W(R+W)^{-1}x$ respectively. The resulting
$T x$ is the cohort share given a first face. With $G=(I-K)^{-1}$,
the predicted probabilities **given the first face and cohort**
are $f T G x/(T x)$ for a return and $\eta T R G x/(T x)$ for
each individual competing exit setting. The inverse sums all
lengths because the transfer radius is below one.

The remaining means are **given a successful face return**.
Its last readiness probability is $T R G x/(T G x)$. For a
subset $D$ of surviving interior transitions the expected count is

$$
J(D)=\frac{T G D G x}{T G x}.
$$

The two factors of $G$ sum all lengths before and after the counted
question. At 6 use $J(K)$ for questions and $J(K-(1-f)W)$ for
ready answers. At another home $j$ let $h$ be the supplied share
of questions at 6 also touching $j$ outside the marker. It is
$55/165$ at 0 and 15 and zero at 1 and 5. Set

$$
D_0=K-(1-f)(R+W)+(N-2)\eta R,\qquad
D_{15}=-2\eta R,\qquad D_1=D_5=0 .
$$

The shared question and shared ready means are
$J(h(R+W)+D_j)$ and $J(dh(R+W)+D_j)$. The proposal geometry
gives an additional $(1-h-f)(1+J(K))$ questions missing 6
and $d$ times this many ready marks. This last conversion uses
the equal total offer shares of the homes. It cannot establish
their equality independently.

For near doubles with the initial answer marginalized, the face return
probability given the first face is .3213161. On successful
returns there are 1.1212008 interior questions at 6 and .8186723
ready marks. The shared question means at 0 and 15 are .5714775
and .4355572. Shared ready means are .5547979 and .4188775.
The [receipt](phase.json) gives every sign, arm and opening
cohort in the order of the [independent clock calculation](forecast.py).

## Controls and limits

* Reversing just the interior ready phase gives −.0625. Removing
  it gives four real contrast roots. Erasing its coherence instead
  drops column rank to three. An inserted .03 radian phase on
  waits alone is recovered separately.
* Changing only the far ready angle by .01 while holding the
  markers and detector fixed gives a maximum discrepancy .0008481
  between the two sign contrasts, against less than $10^{-9}$
  on Duet. A change of material phase per tick would enter the
  two opposite hold responses differently.
* Near and far transfers do not commute. The norm of their
  commutator divided by that of their product is .001501 and
  .001681 for double and vacancy. A single common generator under
  scalar time rescaling and uniform attenuation would commute.
  Local turns and selective loss account for the observations.
* Spacing was chosen for conditioning. The four-column condition
  numbers after scaling range from 1837 to 31026. Rounding input
  scores to six significant digits changes the inferred unsigned
  phase to .04529. The smallest joint probability is about
  $5.39\times10^{-15}$. Replay tolerances are numerical checks.
  No finite counting precision is claimed.

This establishes a material phase response on one released visit.
The [pair comparison](PAIR.md) keeps the two sign measurements
separate when checking their sum against a released work reading.
Proper time, a shared metric, a relation to independently measured
rest energy and spatial dispersion remain open.
