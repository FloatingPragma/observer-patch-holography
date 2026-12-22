# What reaches two listeners when every load stays put?

**Both can detect a launch at 0, two contacts away.** Each home
keeps just its own ready and wait answers. Its first two answers
can miss a difference that its third answer reveals. The predicted
changes are tiny. With equal launch scores one change is about
$3.76\times10^{-10}$ in a single probability. A model with local
memory and a yes or no decision at each contact accounts for all
these readings.

[Calculation](quiet_arms.py) · [Receipt](quiet_arms.json) · [Duet](../SPEC.md).
Run `python -B -m model.candidate_laws.duet.openwave.quiet_arms`
from the repository root. The numbers are ensemble predictions.

## 2a · Two separate records on the same opening

On the 20-home sphere place single loads everywhere, with blank
edges and reserve 3 throughout. Prepare homes 4, 6, 7 and 15 in
$e_0$ and every other spectator in $e_4$. Only 0 changes.
Its launch is in the score-one plane spanned by $e_1,e_2$. The
frame and preparations are supplied. The lottery of offers and
all answers run freely.

Observer 7 hears 0 through 4. Observer 15 hears 0 through 6.
Each scores ready on its own second and third questions after
release. Count each wait as one question. No reports from the
source or the other listener are used in a score. Compare the
two sets of marginal probabilities by preparation. A joint test
of the two listeners on the same trial might reveal more.

In the three columns reverse the sign in $(e_1\pm e_2)/\sqrt2$,
reverse it in $(e_1\pm i e_2)/\sqrt2$, or compare $e_1$ with $e_2$.
The columns are probability differences multiplied by $10^{12}$.

| Observer | Question | $X$ | $Y$ | $Z$ |
|---|---:|---:|---:|---:|
| 7  | 2 | −8.965 | 100.053 | −27.350 |
| 15 | 2 | −23.224 | 100.026 | −16.957 |
| 7  | 3 | −31.735 | 376.056 | −103.938 |
| 15 | 3 | −88.958 | 375.925 | −62.183 |

The first two rows are independent. Choose opposite pure launches
along their normalized cross product in the supplied Bloch frame,
approximately $(0.567824,0.264009,0.779664)$. Using the exact
direction gives equal second rates. The whole first two-bit law at
each listener then agrees. Its first probability is always
$g=e^{-3/16}$ and a wait leaves the ground ray in place, so the
probability of wait then ready is always $(1-g)g$. Yet the third
rates split by about $2.26\times10^{-13}$ at 7 and
$2.53\times10^{-13}$ at 15.

The first **three** rows suffice to forecast the fourth for any
launch pair in this plane. At the independent direction
$(2,-1,3)/\sqrt{14}$ and its opposite, the first three differences
in table units are approximately $-53.462,-52.743,-200.804$.
Applying the unrounded linear combination with coefficients
approximately $(-4.49144,4.03029,1.12263)$ gives $-197.877$,
also obtained by summing the full lottery. This checks the
calculation on a further direction. It is a model prediction,
with no independent sample of trials. Sampling error would be
about $0.00053$ for a million independent trials per sign.

## 1 · Why the arms carry a signal

All 180 classical settings leave the loads, prices and edges
fixed on this opening. Every observer still uses the readiness
filter. A load offer with both ends ready makes opposite signed
turns at the same port. Only this branch changes the local score
probabilities beyond filtering. Ready at one end of a face
comparison has no effect on the other homes. In the upper
doublet D, readiness has a constant probability
$d=e^{(\gamma-3)/16}$. Replacing a relay with D therefore cuts
the signal on that arm, even though all offers still take place.
Indeed the D home's readiness can be generated independently of
all earlier turns. The only connected triplet path is
$7,4,0,6,15$ and offers across a cut through D cannot transmit
the launch. The other arm stays active.

Write $m=e^{-2/16}$, $P=\operatorname{diag}(g,m,m)$ on the triplet.
An offer touches the listener with probability $11/80$. Given a
touch, a specified load edge has weight $w=26/165$. One tilted
edge leads to the relay, the other to D. The axial port leaves
the score unchanged. Let $x$ be the relay's probability of ready
just before the listener's first question, averaged over all
earlier offers. With $\tau=1-|U_{00}|^2=6(2-\sqrt3)/25$ at
either tilted port, the second ready probability is

$$
 g+w g(m-g)\tau(d+x).
$$

Thus a single scalar admission probability per arm suffices for
the second question, even when the two responses are independent.

### The third answer

Keep the other four triplets together. In the backward calculation
let $A$ be the sum of proposal-weighted maps on effects for offers
missing the listener, and $H=(11/80)(I-A)^{-1}$. It averages all
offers before the next question. For every touched triplet use
$F(X)=R^\dagger X R+W^\dagger X W$ with the ready and wait
filters of [the instrument](../candidate.py). On a load substitute
the two turned filters on the both-ready branch, averaging the two
signs together. Tracing out a D partner multiplies that correction
by $d$. Each run of the geometric sum stops with omitted mass at
most $10^{-16}$.

Let $P_k$ act at the relay and set $X=H P_k$. For a listener port
$p$ define

$$
 B_p=\frac{w}{2}\sum_{s=\pm1}R^\dagger
       (U_{p,s}^\dagger P U_{p,s}-P)R .
$$

For the port to D write $C=P+dB_D$, and write $B$ for the
relay port's $B_p$. Immediately after the first question,
the effect for ready on question three is $C\otimes I+B\otimes X$.
Pull this through the first question and then through $H$ again.
In particular, on a both-ready relay contact, put $v=U_{p,s}e_0$
and $T=U_{p,-s}R$ at the relay. The correction to the passive
$B\otimes X$ term for that sign, after taking the ground reading
at the listener, is

$$
 \frac{wg}{2}\left[(v^\dagger Bv)T^\dagger X T
               -B_{00}R^\dagger X R\right].
$$

Even when the listener coefficient is unchanged, the relay may
turn. Omitting that change gives an incorrect third probability.
The computation includes all eight reply words per listener.
It checks the sum after removing disjoint offers against the
one retaining them, with tolerance $3\times10^{-17}$ on each
word contrast. These are floating-point consistency checks.
The [three-triplet version](QUIET_RANK.md) has a separate interval
proof, with homes 4 and 7 now in D. On that preparation the full
three-bit law of 15 alone has rank three.

## 2a · What matching the source's answers misses

Here is a control with **fixed addresses**, separate from the
free comparison above. On the same five-triplet preparation take
the two $Y$ launches. Offer two 0–6 loads with independent fair
signs and one 0–6 reserve question. Keep trials on which both
ends answer ready all three times. The reserve still pays nothing.
Then offer a fair 6–15 load and a 6–15 reserve question. Read
15's readiness on the latter. Average all answers at the final
two offers.

| Launch | Accepted fraction | Ready probability at 15 given acceptance |
|---|---:|---:|
| $+i$ | .39580312 | .83141212914 |
| $-i$ | .39255288 | .83141202498 |

Matching all six earlier ready bits leaves a difference of
$1.04154\times10^{-7}$. Restoring the two signed settings removes
it in each of the four groups. For example the two negative turns
give .83143177399 on either launch. The launch changes the weights
of the groups among the accepted trials. Keeping all answers on
the first reserve offer also removes the contrast, giving
.83141109215 for both signs. The [calculation](quiet_arms.py)
uses the executable comparison on each branch.

### Which record suffices?

Fix a product opening apart from the preparation at 0, without
any shared random label correlated with it. Specify a stopping
rule on the records, the same for both launches. For each finite
history take the ordered list at 0 through the stop. Include each
ready or wait and each actual turn with its port and sign.
A ready answer with no turn needs to be distinguished from a turn.

On this quiet domain every joint branch is a product of local
filters followed by the agreed turns. There is no exchange or
joint projection. The probability of a complete history factors
as the squared norm of the ordered local product applied to the
launch at 0, times a term independent of that launch. The latter
includes the lottery and all other homes. At a fixed list at 0
the first factor is common and cancels on conditioning. Summing
over omitted histories therefore gives **the same law of every
outside record through the stop**, wherever the list has positive
weight on both launches. This also holds for mixtures local to 0
by averaging its factor. A signed turn can influence later answers
through local memory. No extra signal is needed to explain them.

**2b · Comparing events.** The factorization also applies to a
finite causal past of a listener's chosen question. Condition first
on proposed contacts. The required predecessors are fixed by the
contact lists, and summing unobserved outcomes outside that past
preserves the marginal on it. Use the complete source list in that
past, identified from the [shared event order](HISTORIES.md).
A fixed earlier prefix can leave later source events unmatched.
The free detector does not need to receive this list to count its
own answers. Reconstructing the list is a separate comparison
after record delivery.

## What this tests about a field

At [stationary relay and detector preparations](QUIET_ECHO.md)
even the first two answers are screened for every launch, yet
the third responds. [Differences can survive arbitrarily late](QUIET_MEMORY.md)
while [fresh contrasts decay](QUIET_DECAY.md). A
[stable free Maxwell cell](QUIET_WAVE.md) with a fixed step
and a fixed affine detector gives a different prediction on a
finite list of delays. These exclusions apply to their stated
preparations and clocks. A supplied two-level frame has no
calibrated orientation transverse to a measured range. For
OW-29, test a common field prediction at moved detectors with
independent range, bearing and clock measurements. The same
histories must supply the current and field evolution.
