# One sign that observer 15 can keep

Duet L0 · 1 and 2a · OW-06

**If the quiet settings are forgotten, complete loss of the upper
coherence after each turn predicts the same terminal readings as
Duet.** Keeping just the direction of the first turn separates
these accounts. No extra analyzer or coherent launch is needed.

[Calculation](turns.py) · [Receipt](turns.json) ·
[Unsigned forecast](forecast.py). From the repository root run

~~~sh
python -B -m model.candidate_laws.duet.openwave.quiet_partner.turns
~~~

## The two records

Launch the sharp sign 0→6 on the first joint approval touching
0 or 6 and retain phase tag 4 at 0. Count 6's questions after
launch through its first departure. Require a strict exit at
6–15. Observer 6 reports the final load setting $t$ in {0,1}
and whether its tag was 4. On the same terminal receipt observer
15 can report the sign $\epsilon=2b-1$ of the **first** jointly
approved quiet 10–15 load comparison since opening, or zero if absent.
Include any such questions before launch.

With the fourth opposite sign at 10, this load comparison is quiet.
After $K$ such approvals let $m$ be the sum of their signs. With
the opposite at 12 instead, the same question between a single
and a sign is unfunded. The setting still exists and gives a
control with no turn. Failed approvals, the ledger and the two
clocks require no corrections for the quiet setting directions.
Only the upper orientation changes.

## What the settings reveal

Let $P_t(m)$ be the probability of tag 4 at 6 conditional on $t$
and a specified quiet history. Other terminal tags and work
outcomes are marginalized. For either travelling sign the native
response is

$$
2P_t(m)-1=C\cos(m\tau)+B_t\sin(m\tau),\qquad \tau=\pi/6 .
$$

At 15 the upper hand starts on ray 4. Ready and wait act on
this entire doublet by scalars. Through the stop, no other
comparison turns it before the 6–15 exit. The signs on edge
10–15 act by powers of one port-1 rotation. At strict exit the
traveller occupies the triplet, the joint sign is trivial, and
the upper hand reaches 6 after a port-5 turn.

In the [port coordinates](../TURN_WORDS.md) put $g=(1-\sqrt5)/2$
and $r=\sqrt{1+g^2}$. The two unit axes are $(1,g,0)/r$ and
$(g,0,1)/r$. Applying the two rotations to the starting pole and
projecting on the same pole gives

$$
C=\cos\tau+(1-\cos\tau)/r^2,\quad
B_t=-(1-\cos\tau)g^2/r^3+(2t-1)/(2\sqrt5).
$$

These coefficients can also be recovered from the detector.
Use only $m=0,+1,-1$. The mean of the two signed contrasts
divided by the zero-turn contrast gives $\cos\tau$. Their
difference divided by $2\sin\tau$ gives $B_t$ with the orientation
set by the signed settings.

| $m$ | Setting 0 | Setting 1 |
|---|---:|---:|
| 0 | .9814852 | .9814852 |
| +1 | .8532019 | .9650053 |
| −1 | .9807549 | .8689515 |
| +6 | .0185148 | .0185148 |
| +12 | .9814852 | .9814852 |

The two response rows $(C,B_t)$ have least singular value
.31605. They recover both quadratures for every residue modulo
12. The closest two probability pairs differ by .11254 in
Euclidean distance. These are ensemble probabilities. Even using
**all** work and phase tags at both homes, the optimal probability
of guessing the direction of one fair turn is only .555902.
The verifier sums all terminal branches for this comparison.

## A statistic that tests the lost coherence

Treat the two terminal settings as fair. With $I$ the indicator
of tag 4, score either $\epsilon(2t-1) I$ or
$\epsilon(1-2t)(1-I)$. The two expectations agree because the
setting is independent of the first sign. The latter score has
smaller variance in the one-question test. At $K=k\ge1$ quiet
turns, independent fair signs give
$E[\epsilon\sin(m\tau)]=\sin\tau\cos^{k-1}\tau$.
Thus both expectations equal $\cos^{k-1}\tau/(8\sqrt5)$.
At 12 both expectations vanish.

In the competing calculation erase the off-diagonal entries in
the 3,4 basis at 15 after every quiet turn. At one turn, both
directions now give .9169784 at both exit settings. The sign
score vanishes. Nevertheless a fair mixture of the two unitary
turns maps the starting polarization to $\cos\tau$ times itself,
since its axis is perpendicular to the initial pole. The erased
map does exactly the same for **either** turn. By iteration every
unsigned terminal prediction agrees at every $K$. A classical
memory retaining the signed residue also fits the signed test.

### Free histories including every earlier refusal

Given strict departure on question $n$ at 6, the generating
function of the count is

$$
G_n(z)=\frac{A}{A+h(1-z)}
       \left(\frac{T}{T+h(1-z)}\right)^n .
$$

$A$ is the approval probability touching 0 or 6 before launch,
$T$ is the probability of touching 6, and $h$ is the probability
of an approved 10–15 load contact per proposal. Before launch
the quiet approvals compete with the first joint approval
touching either launch home. After launch they compete with
each successive question at 6. These disjoint classes give the
geometric counts above. Eligibility at 6 and the departure class
are independent of the intervening quiet settings and counts.
The verifier enumerates the opening hazards and checks the
signed average over all sign words through eight turns.

With $c=\cos\tau$ the predicted score is
$[G_n(c)-G_n(0)]/(8\sqrt5 c)$. For $n=1$ this is .0123011 given
the strict hit. Its probability per tagged launch is .1280822.
With every miss scored zero the signed mean is **.00157555**.
The second moments are .0262429 for the tag-4 score and .00273836
for its complement. Excluding all face-4 contacts involving 6
also removes prelaunch refusals. Add their hazard to $A$ in the
generating function and keep their loss in the original denominator.
The resulting one-question signed mean is .00153886. These are
calculated probabilities.

### A check on the recorded directions

In the [draws at 10](sample.json), 16,701 of 131,072 launches
end in strict cancellation on question one. The second statistic
above gives 254 positive and 71 negative scores, with all others
zero including the misses. Its mean per launch is .001396
against .001576 predicted, with standard error .0001445 under
the model. Under complete erasure the first sign is fair even
conditional on a nonzero score. The upper binomial tail for
254 of 325 is $1.35\times10^{-25}$. The [comparison](compare.json)
uses the original draws with the first direction retained on
replay. The [precision control](EARLY.md) also tests an orientation
that fits the unsigned data closely.

## Exactly what is hidden

The settings at 15 are ordered in its own journal. Given only
the terminal readings and matched histories of the traveller,
permutations of the quiet signs with unchanged sum are
indistinguishable. A hidden distribution of sums enters through
$E[e^{im\tau}]$ alone. For example take two fixed eight-letter
words of equal probability with sums 0 and 6, or two with sums
2 and 8. The two equal mixtures give identical work and phase
tables at both sites. The receipt checks this directly.

The internal rotation has period twelve. Its full native doublet
matrix then equals the identity. An overall phase of this pure
upper input would also drop out of the terminal probabilities.
The [separate winding comparison](../ROTATION.md) uses a coherent
reference. This experiment provides no physical rotation standard,
angular momentum calibration or observable full-turn minus sign.
