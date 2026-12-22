# Transmission to the next two partners

[Measurements](README.md) · [Law](../../unison_loom/law.py) ·
[Load pass](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/sphere.py) · [Proof](Signal.lean)

## 1 · Isolate the inputs without selecting the outcome

Use [the authenticated settlements and manifest hashes](../outside_survey/REPLAY.md).
Both receivers independently verify and unpack their deliveries.
Their active words agree. The third digit of the exterior
partner's four-digit ternary word gives the immediate answer.
The fourth digit of the central partner's word must agree.
This remains the answer even if the exterior partner has
another appointment later. No later opening, sign of a hand
or private seal answer enters the detector.

Use all active writes through consent, including 426 launches
in the final writes of the 176 L2 settlements and 22 in the
final writes of the four L3 settlements. A write has the
reference calibration $\pi/(6\log 3)$ in modular units. Its
three appointments are ordered at each home. There is no
separate clock calibration between those appointments.

Let A and B meet first at both homes. Require an odd entering
total. Set $q$ equal to that total minus two. Let $X=1$ if
A leaves with $1+q$, otherwise $X=0$. The common electric
mean cancels from the difference of the two readings. With
the unpulsed independent errors, either side wins with
probability one half. This uses the ideal continuous noise
instrument. The reader checks each recorded decision against
the two measured openings.

For each potential launch, take the five contacts at A and B
in this write. Find the ancestors of the four outside inputs
by following the preceding appointments in the load reports.
Reject a launch if these ancestors include one of its own
five contacts. Among the remaining odd launches take the
lowest edge index first. Keep adding launches if their five
contacts are disjoint from all previously chosen contacts
and neither group supplies the other's outside inputs.
Input ancestors can overlap each other.

In an active write, condition on the preceding history and
the comparison signs outside the selected groups. This fixes
the outside loads while leaving the five signs in each group
independent and fair. The argument uses the cancellation
of the common electric reading at every comparator. The
observers need only the four measured inputs for prediction.
The conditioning proves the forecast valid even when some
inputs are acquired later in the same write. It does not
give an observer those inputs in advance.

The [primary selection](read.py) uses ancestor sets for every
contact and the latest legal schedule. The [independent check](test_independent.py)
propagates labels from mutual first contacts in ballot order
and checks every appointment of L2-826093 from the delivered
opening signs in the earliest schedule. Of 59 mutual first
contacts, one has feedback. The two calculations agree on all
417 chosen cases across the sphere's active writes.

## 2a · The signal kernel

On one side the entering load after the launch is $n=1+qx$
where $x=X$ at A and $1-X$ at B. Call the outside inputs $c,d$.
Let $i$ be the first comparison bit in favour of the central
home, $j$ the second in favour of the outside partner. Each
bit counts even when the loads force the same answer. The
second outside partner reads

$$
 Y=\left\lfloor\frac{\lfloor(n+c+i)/2\rfloor + d+j}{2}\right\rfloor
   =\left\lfloor\frac{n+c+2d+i+2j}{4}\right\rfloor.
$$

Thus $K(k,y)=\max(0,4-|4y-k|)/4$ is its probability of $y$
at $k=n+c+2d$. The [Lean calculation](Signal.lean) checks the
combined floors and sum. A [native load pass](test_independent.py)
checks the full probability table. The conditional joint
forecast $P_X$ for $(Y_A,Y_B)$ multiplies the two kernels.

Define the observable

$$
 Z=q\left[Y_A-Y_B-\frac{c_A-c_B+2(d_A-d_B)}4\right].
$$

The conditional expectation given the launch and inputs is
$(2X-1)/4$. The response $B=(2X-1)Z$ therefore has mean
$1/4$. This also follows by replacing each comparison by
averaging its two incoming loads. The conditional mean of
either outgoing load is their average for every incoming
pair. Iterating conditional expectation along any fixed
schedule inside one active write gives the product of the
pair averaging matrices. These matrices commute on disjoint
contacts. Consequently a change of opening loads changes
the mean output by that same linear operator at every
background. Extending this argument across future writes
selected by survival would require another proof.

To test the null of a fair launch independent of both answers
conditional on the inputs and preceding comparisons, use a
factor

$$
 0.1+0.9\frac{2P_X(Y)}{P_0(Y)+P_1(Y)}
$$

per case, with value one when both forecasts vanish. Averaging
the factor over the two launch answers gives exactly one for
every $Y$. The null can use an unknown joint distribution of
the outside readings. A reversed launch and the pre-contact
values $d_A,d_B$ are separate control scores.

## 2b · Compare with an apparent pull

When all four inputs are singles or $1+q$, put
$g=q(c_A+d_A-c_B-d_B)$. For $g\ne0$ the observable
$W=\operatorname{sign}(g)Z$ uses only the discrepancy type,
the four inputs and the two outside outputs. If the odds for
A were $4^g$, its mean would be
$(4^{|g|}-1)/(4(4^{|g|}+1))$. This gives $3/20$ and
$15/68$ at the two gaps. For the fair law it is zero.
This is an alternative conditional distribution given the
outside inputs. Reading the four inputs is legitimate here
because the selected decisions cannot affect them.

The score compares the outside likelihoods
$(P_0+P_1)/2$ and $(P_0+4^gP_1)/(1+4^g)$. Replacing $g$ by
$-g$ tests the opposite preference. Both comparisons hold
the downstream kernels fixed. The [earlier calculation](../reunion_stock/MOTION.md)
of conditional odds with four actual holds remains valid.

## Bounds on the mean

For either $V=B$ or $V=W$, $|V|\le3.5$ even without the
rounding law. To test conditional means at most $m$ take the
equal mixture over $\lambda=0.01,0.03,0.10,0.20$ of

$$
 \prod_i [1+\lambda(V_i-m)] .
$$

For the other direction change the plus to minus. All factors
are positive for $|m|\le0.5$. Their conditional means are at
most one under the respective sequential null. The
[mean reader](means.py) inverts the two tests in that window.
A bound can be absent when the data are too sparse. Bounds
concern a common conditional mean or a uniform one-sided claim.
No assumption of identical variance is required.

Each separate score multiplies the factors in selection order
within an active write. The next write is included exactly
when the previous one has not settled. Under the corresponding
sequential null these products have expectation at most one
through the stopping rule, by nonnegativity and conditional
expectation. For pooled scores we assume independent bookings.
A log threshold of $\log(200\times64/0.01)$ allows a union
bound over the specified comparisons, including individual
histories and pools. Scores on the same reports are never
multiplied together. The archive and the choice of questions
are exploratory. A new set of settlements would test replication.

## Replay

Use the [same paths](../outside_survey/REPLAY.md) from the
repository root. The first two commands replace the derived
summaries. The tests need only the checkout.

~~~sh
m=model.candidate_laws.unison_spindle.free_signal
p=model/candidate_laws/unison_spindle/free_signal
python -m "$m.read" "$DATA" "$RUN" "$L3"
python -m "$m.means"
python -m pytest -q "$p"
(cd Lean && lake env lean "../$p/Signal.lean")
~~~

[Histograms](read.json) retain frequencies in increasing
quarter units from −3.5 to 3.5. The [second test](test_signal.py)
checks the illustrated meeting, both scores for every input and
output, the pooling and the inversion of the bounds. These
finite sums add no observations. The exterior readings also
agree for Loom on identical bookings, since the free turn
of the hand does not affect this comparison.
