# Where could a clock affect the field?

**The larger spheres test all 480 contacts.** Every contact has
at least one hand that traverses just that link during a write.
The paths together still span the contact space when requiring
49 later active writes. For responses confined to circulation,
the span suffices through 86 later writes. At 87 a complete
hexagon escapes the test. These are statements about which
linear couplings can preserve a probability law exactly.
The [finite sample](IMPULSE_NOISE.md) has much less resolving power.

[Reader](hand_routes.py) · [Independent ranks](test_impulse_noise.py)
· [Algebra](ImpulseNoise.lean) · [Signed impulse](SIGN_IMPULSE.md)

## 1 · What is actually coupled?

In [Loom](../unison_loom/law.py) a field changes a hand.
The subsequent loop and momentum update use links and transfers.
Neither the hand nor its sign enters this update or the choice of
the next transfer. [Spindle](law.py) changes the hand's free turn.
Holding the other settings and random streams fixed, a change to
that turn alone leaves the transfers and analogue reports unchanged.
This follows one write at a time from the two update calls.
A change of the sign stream also preserves those readings.

Every exchange changes the loads at both ends. The last exchange
of a transported hand therefore places it at a home that will
[read and reset](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/law.py) in that write, for
either sign. The [three-pulse test](PULSE_CLOCK.md) requires
coherence through three successive samples and a controllable
coupling to one projected mode. Repeating native exchanges cannot
supply that sequence. Even applying three signed phases of a
commuting classical coordinate in the proposed balanced protocol
would give conjugate displacement factors and zero quadratic phase.

## 2a · Which routes are available?

Observers 0 and 79 on L1 or 0 and 319 on L2 check both deliveries
for each of the eight [Spindle bookings](manifest.json).
The [Loom releases](../unison_loom/manifest.json) are checked
independently. The LF manifest digests are

* Spindle `ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767`
* Loom `e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`

Compare every ordered before and after word, the sign trigger mask,
both opening reports, loop channels and closing reading. These
agree across releases. Do not equate the hand outcomes. Count the
shared input once. A write lag indexes successive reports from the
same origins. Nothing requires a globally synchronized clock.

Give each carried hand a row $T$ indexed by contact. Add one for a
crossing from the lower address, minus one for the opposite direction.
Swap the partial paths with the hands. Each seam appears once in a
write. Check both endpoints' versions. Over 420 active writes the
6,307 exchanges give 9,923 carried hands out of 10,163 triggered signs.
The longest route crosses six links. The [signed test](SIGN_IMPULSE.md)
used a shorter window. No sign value selects a path here.

## 2b · Exact equality of ideal conditional laws

Use the [calibrated residual](RECIPROCAL.md) $C-O+hkG-J$ in
a specified field direction. It has a Gaussian distribution
conditional on the geometry, opening differences, loads and
contact settings. One can also use its unprojected seam version
from the [electric balance](../unison_loom/BALANCE.md).
The native characteristic function is everywhere nonzero.

Consider a changed instrument. Trace over the signs as in the
[reciprocal calculation](RECIPROCAL.md). The initial and reset
hand places equal weight on the two invariant blocks. The free
turns and the prescribed gates preserve both. Every transported
hand is read and reset that write. Thus the central phase gives
an independent fair choice of $1/3$ or $-1/2$ per carried hand
when marginalizing the sign. This is a calculation of the
distribution. The observer never reads a block label. The common
mean cancels over opposite traversals.

Suppose a fixed linear map $L_d$ sends the centred path at a lag
$d$ to the reported residual, with the factor $5/12$ and any
gains absorbed into $L_d$. Use the same map for the four histories
of a given level. Assume that the remaining contribution is
independent of this fair block choice. Its distribution may
otherwise be arbitrary. For a route $T$ with an available
response write, put $v=L_dT^\top$. If $v\ne0$, its independent
sign multiplies the characteristic function at frequency $u$
by $\cos(u^\top v)$. At $u=\pi v/(2\|v\|^2)$ this vanishes.
Thus equality of the conditional laws forces $v=0$.
With native covariance $\Sigma$ the total variation distance
is at least

$$
\frac12\exp\left(-\frac{\pi^2 v^\top\Sigma v}{8\|v\|^4}\right).
$$

This can be extremely small. Independently, for a Gaussian
remainder and multiple independent kicks, the fourth cumulant
in direction $w$ is $-2\sum_i(w^\top v_i)^4$. It vanishes
only if every projected kick vanishes. The tests concern ideal
continuous meters. Finite precision, correlated compensation,
path-dependent coefficients or feedback into the settings
require their own argument.

## Which responses must vanish?

Keep a row only when its origin write plus the tested lag lies
inside the active reports. Eliminate a coefficient whenever a
row contains just one surviving contact. The remaining traversed
contacts resolve completely at the quoted boundaries.

| Homes | Single-link rows cover | Full span at zero lag | Last full lag | Last lag for circulation |
|---|---:|---:|---:|---:|
| 80 | 117 | 118 of 120 | none | 16 |
| 320 | 480 | 480 of 480 | 49 | 86 |

At lag zero L1 misses 20–78 and 37–39. On L2 at lag 49,
479 contacts are direct and one follows by elimination.
For example at L2-7093 write 38 a hand crosses just 163
to 161. Its response is available through write 87.
At lag 50 this contact is absent in every eligible window.
A map reading only that coefficient can escape detection.

If each row of $L_d$ has zero divergence at every home, any
surviving support on a forest vanishes by removing leaves.
This includes the eight angular projections. It supplies
a sufficient range for that smaller family. For general
circulation the following oriented cycles on unused links
give sharp counterexamples.

* At lag 17 on L1 use 58, 41, 61, 22, 76, 58.
* At lag 87 on L2 use 226, 161, 163, 160, 224, 227, 226.

The checks evaluate those maps at the first missed lag and
at the preceding lag. A second elimination uses binary rank
on the paths and, for circulation, the divergence rows. A
full binary rank exhibits an odd minor over the integers.
Another implementation follows the other endpoint and
a different legal appointment order in all eight modes.

~~~sh
python -B -m model.candidate_laws.unison_spindle.hand_routes
python -B -m pytest -q model/candidate_laws/unison_spindle/test_impulse_noise.py
~~~
