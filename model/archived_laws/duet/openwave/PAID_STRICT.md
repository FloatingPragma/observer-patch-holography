# Can a cancellation phase predict a later payment?

**Yes, if the observers retain one phase answer.** At matching
contacts and tick counts, a third observer receives a payment
with probability .869533 on one preparation and .915714 on
the other, conditional on the specified next offer. Comparing
all the phase answers explains the difference. With the key
phase answer omitted, the complete law of fresh reports agrees
even for arbitrarily long follow-up.

[Calculation](paid_strict.py) · [Receipt](paid_strict.json) ·
[Strict comparison](STRICT.md) · [Late bounds](PAID_DECAY.md).
Run `python -B -m model.candidate_laws.duet.openwave.paid_strict`
from the repository root.

## 1 · One strict cancellation

Use the calibrated [strict opening](strict.py) at L0 with the
vacancy at 0, double at 1, equal reserves 3 and blank edges.
Choose setting 0 for the comparison and the interference detector
at 0. The initial hand at each end inverts the admitted turn and
ready filter on two occupied levels. This apparatus is supplied.
For the second preparation reverse only the upper component at 1.
Keep all other hands in $e_4$. Write $s=+1,-1$ for the preparations.

Match 0 and 1's common first question on this setting. Require
both ready. Keep work **labels** 0 and 1 at the respective ends.
In this branch all loads become single, one edge is written and
each endpoint has a spare half. The one edge is too small to pay
a face. All subsequent load comparisons are quiet. Neither the
energy released nor the price written depends on $s$.

Call the phase answer at 0 $X=+1$ for label 0 and $X=-1$ for 3.
At 1 call labels 0 and 3 the lower tag and label 4 the upper tag.
These names refer to what the detector distinguishes **at** the
strict comparison. Either lower-tag output persists as a coherent
hand with half its weight in each of the two clock types.

For the work at 0, the two occupied alternatives have squared
filter weights $11/15$ and $2/15$. Work 1 at the other end
attenuates both alternatives equally. Thus the two tags have
equal prior weight on this work pair. The [joint sign](STRICT.md)
reverses the interference between them, with visibility

$$
 v=\frac{2\sqrt{22}}{13}=.721602425\ldots,\qquad
 \Pr(\text{lower tag}\mid X,s)=\frac{1+sXv}{2}.
$$

The entire work pair with $X=+1$ has probability .023228922757
on the specified load offer, including readiness. This probability
is the same for both preparations. Dephasing the alternative at 1
averages the two signs. Removing the controlled sign would remove
the dependence of the tag on $X$, as in the [strict control](STRICT.md).

## 2a · Same addresses and ready ticks at both ends

Let the listener be 2. The same test uses 5 on a second face.

1. Require the strict comparison above, with $X=+1$. It must be
   the first question touching either endpoint or the listener.
2. The next question touching any of those three homes must be
   the stable face $(0,1,2,3,4)$ at choice 0, with **all five**
   ready. This is tick 2 for 0 and 1 and tick 1 for 2. Store
   every answer except the phase answer at 1. Call this match $M$.
3. For the early test only, ask whether the next question touching
   1 or 2 is the reserve offer $1\to2$. Score a hit if it is
   and 2's reserve rises from 3 to 3.5. Score other offers and
   waits as misses. The conditional payment column below restricts
   to this offer before either reply is used.

For 5 replace the face by $(0,1,5,6,15)$, the offer by $1\to5$
and match on the corresponding local records. The listener's first
contact is shared by both endpoints. The other two face participants
can have earlier questions. They retain their upper clock type
and floor price because neither half can leave its endpoint before
the face. The [actual proposal weights](release.py) for the three
required settings in order are $6.5/167.5,\ 2.5/167.5,\ 1/125$,
including both possible orders of unrelated contacts by summing
over every offer missing the waiting observers.

| Preparation | $\Pr(M)$ per opening | Payment given $M$ and offer | Hit per opening |
|---|---:|---:|---:|
| Plus | $9.696579\times10^{-6}$ | .869532886 | $6.745195\times10^{-8}$ |
| Minus | $1.026134\times10^{-5}$ | .915714123 | $7.517165\times10^{-8}$ |

All entries are finite model predictions. The match selects
different fractions of the two preparations. The roughly 4.62
percentage point conditional split requires a very rare match.
Both listener addresses are checked through the executable.
They are alternative tests with different face matches.

### Predicting the split without a new fit

Use the [floor probabilities](PAID_LAUNCH.md)
$g=e^{-3/16},\ d=e^{(\gamma-3)/16}$ and $r=e^{-1/32}$.
Write T for the lower triplet and D for the upper doublet.
The T weight at 1 just after the strict reading and after the
additional ready answer on the face is respectively

$$
 t_s=\frac{1+sv}{4},\qquad
 w_s=\frac{g t_s}{g t_s+d(1-t_s)} .
$$

The factor of four arises because the lower tag projects onto
a hand with T weight $1/2$. In T that component is ground and
no intervening turn touches 1. At 0 either phase result has the
same face-ready probability $r(g+d)/2$. The three upper face
partners each contribute $d$. At 1 the remaining factor is
$r[g t_s+d(1-t_s)]$. The resulting $w_s$ values are .390825402
and .059721360. Multiplying 1's next ready probability by the
listener's gives the payment column

$$
 \Pr(\text{paid}\mid M,1\to h)=rd[g w_s+d(1-w_s)] .
$$

**Restore the missing phase at 1.** At fixed label 0 or 3 the
payment probability is $rd(g^2+d^2)/(g+d)=.859998433$ on either
preparation. At fixed label 4 it is $rd^2=.924043850$ on both.
The ratios of the two preparations' joint probabilities for $M$
with each of these labels are $(1+v)/(1-v)=6.183971$ for 0 or 3
and its reciprocal for 4. Thus keeping two contact addresses and
all their ticks can still hide an important detector outcome.
This is a different situation from a [quiet turn before a payment](PAID_INCOMING.md).

### Does the information travel in the outgoing payments?

**Omit the first phase answer $X$ instead.** Include both of its
values with their original probabilities. The two preparations
now give exactly the same joint law of every fresh continuation,
even retaining the other phase at 1. Exclude the preparation label,
copies of $X$, and any earlier records or identifiers that reveal it.
No feedback from the omitted record is used.

On the specified strict branch, reversing the incoming upper
component permutes the two phase labels at 0. The calculation
checks the permutation for every
work pair and every phase output. The two resulting hands at 0 are
$(e_0\pm e_3)/\sqrt2$. Their diagonal T and D blocks agree.
After cancellation every branch preserves the blocks at every
home. The [effect of any future record](QUIET_MEMORY.md) is
block diagonal, so it has identical probability for the two hands.
This includes joint comparisons, selected later contacts and all
payments. It also applies to a continuation of unbounded duration
since the probability laws agree on all finite prefixes.

**Can another record recover $X$?** Even given $s$, the specified
work answers and the tag at 1, both labels at 0 have positive
probability. The better guess errs with probability
$(1-v)/2=.139198788$ on either tag. No future word improves this
probability. If both work answers are the middle one, the visibility
is one, so the tag and input then determine $X$. The work choice
matters. [A receiver counting payments](PAID_STREAM.md) can still
recover the surviving clock type at 1.

## 2b · Late traffic on the same records

Start afresh from $M$ **without** requiring step 3. Observer $h$
counts its own further questions or ready ticks. At its next
mark after $n$ such marks score a receipt from 1. In a separate
column score payment to 1 at that same mark. The [two-half
bound](PAID_DECAY.md) applies to both, since at most two homes
have a T component and the signed edge is stable. For each
clock take the weighted mean of the DT and DD rates with weights
$w_s$ and $1-w_s$ respectively. The first letter denotes the
listener. The rates below apply in **each** direction.

| Mark at 2 or 5 | Plus | Minus |
|---|---:|---:|
| Question | .001015555 | .001056119 |
| Ready tick | .001043296 | .001084968 |

The numbers are rounded limits. At 600,000 marks the error from
the unrounded limit is below $10^{-14}$. A change in the selected
mixture predicts a lasting difference in traffic while the late
net current on this edge vanishes. This explains a detector
correlation after a joint cancellation. Assigning a radiated
product or momentum to the difference would require an additional
independent measurement for OW-08.
