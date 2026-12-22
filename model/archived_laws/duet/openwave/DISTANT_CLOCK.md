# Two answers on a distant clock

**The probability of one answer at 10 is the same in two
preparations. The probability of two successive stable answers
differs by more than .00000358.** A random gate calibrated to
one mean reproduces most of the difference.

[Calculation](distant_clock.py) · [Certified intervals](distant_clock.json)
· [Quiet relay](QUIET_ECHO.md). Run
`python -B -m model.candidate_laws.duet.openwave.distant_clock`.
These are bounds for the free lottery, with no sampled trial count.

## 2a · Count only the face questions

Use all singles on L0 with price 3 everywhere and blank edges.
Observer 10 counts every face-4 question on its own list, including
waits. The face involves 6, 10, 11, 15 and 16. A stable answer means
all five were ready. There are no payments or load changes. Place
a triplet at relay 6 and another at 0 or 4. Other hands start at
$e_4$. Neither source is ever needed as a direct message to 10.
Only 0 can turn the relay on their common edge. The reader ignores
forwarded journals.

Prepare each triplet independently with probabilities proportional
to $(1,e^{-1/16},e^{-1/16})$ in its score basis. The ready part of
this ensemble is proportional to the identity. Any subsequent
conditional turn preserves that part. The wait restores the
remaining diagonal weight. Summing all answers therefore preserves
the product ensemble even at fixed addresses. Define
$g=e^{-3/16}$, $m=e^{-2/16}$,
$\omega=3/(1/g+2/m)$ and $d=e^{(\gamma-3)/16}$.
One stable probability is $\omega d^4=.7852431767$ in both cases.

| Partner of 6 on the edge to 0 | Two stable answers |
|---|---:|
| Upper hand, triplet at 4 | .617068447893 |
| Triplet at 0 | .617072028834 |
| Independent gate of probability $\omega$ on that edge | .617072026971 |

The error on each entry is below $4\times10^{-11}$. The third
row changes the instrument. Its discrepancy from the second is
only $1.863\times10^{-9}$. A mean admission rate can largely
imitate this effect.

## 1 · Summing unobserved offers

Use the one-proposal channel $L$ on the relevant triplet or pair
of triplets. The selected face has probability $f=1/48$, passive
channel $P$ and stable subchannel $S$. With $M=L-fP$, set

$$
R=f(I-M)^{-1},\qquad U=PR,\qquad H=SR .
$$

The geometric series for $R$ sums every skipped offer before the
next face question. Its total map preserves trace. The checker
constructs $L$ from the diagonal filters and paired turns. For
two triplets the shared addresses have weight $1/15$ and
opposite turns occur on their one common load edge. The full
map agrees with the independent [relay calculation](quiet_echo.py).
The stationary two-answer probability is $\tau H^2 v$ with
$\tau$ the trace row and $v$ the product preparation.

A numerical solve only proposes a centre $\mu$ and a Hermitian
potential $b$. Interval arithmetic verifies $\|b\|_F<1$ and

$$
\|\tau H^2+b U^2-b-\mu\tau\|_{\rm op}<4\times10^{-11}.
$$

To check each proposed row $x\approx yR$, bound the sum of
absolute entries of $48(x-xM)-y$. Right multiplication of this
residual by $R$ gives the error, bounded on all normalized inputs.
The other channels preserve or decrease trace on positive inputs.
Applying the final inequality to the stationary preparation gives
the table.

For any earlier history, the indicator of both stable in a
disjoint pair plus the change of potential has conditional mean
within this error of $\mu$. Its conditional range has length at
most three. The accumulated potential costs at most two. With $n$
pairs and margin $a$ from the certified interval to .617070238,
the one-sided martingale bound is
$\exp[-2(na-2)^2/(9n)]$ when $na>2$. With $24$ trillion pairs
per arm, both error bounds sum to less than .005. This is an
impractically large sufficient bound.

## 2b · A comparison requiring four answers

At 0 use face 0 with relay 3 and a triplet at 8 or 18. Also use
face 11 with relay 16 and a triplet at 11 or 10. The first choice
in each pair activates the corresponding relay edge. Compare fair
choices always equal with fair choices always opposite. Four
triplets are present in either case.

No offer involves both chosen sources. At fixed addresses the
two relay instruments factor with independent preparations. Any
shared passive questions have product filters when their replies
are ignored. Other hands have constant readiness. Each direct
reply at 0 can see at most one relay, and a single reply from
either relay has its stationary marginal. Thus any three direct
questions at 0 have identical laws across these mixtures. This
excludes forwarded histories and holds for the stated preparations.

Count the first two face-0 questions, then the next two face-11
questions, ignoring all others. The second arm remains stationary
at the switch. The difference in probability of four stable
answers is half the square of the two-answer gap, greater than
$6.411\times10^{-12}$. A long history can classify the fixed
choices of a single opening. The distribution of choices requires
repeated openings.

There is a contact path through a relay. No faster-than-contact
signal follows. These statistics give neither a range nor a
gravitational clock shift or a calibrated propagation speed.
