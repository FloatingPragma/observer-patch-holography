# Can the sender distinguish travel from waiting?

Observer 0 pays a half unit to a neighbour. Other homes pass it on.
When 0 gets it back, how many ready answers has 0 counted on face
questions? The holders' local counts predict the distribution of
this reading, even on long trips. A deliberately [delayed
reply](controls/README.md) changes the prediction.

[Duet](../../README.md) and [Duet Shared](README.md) make the
same prediction here. This test has only one surplus. The comparison
with two or more occupied homes in the [flight experiment](TRIALS.md)
can distinguish them. The final law remains open.

## 1 · What is carried

Use the complete Level 0 sphere, single loads, blank edges, upper hand
4 everywhere and reserve 3 at each home. Put an extra half at 0 or 13.
These are supplied preparations in a settled load sector. All ordinary
proposals run. Only a reserve transfer from the current holder moves
the half. Every receiving home can identify the half by the change
in its reserve. With no spare half, no transfer occurs in any of the
eight controls of 2,048 proposals each.

Use the [full Python rules](pulses.py). The Collider supplies no
readings here. Each home keeps local counts of ready answers, including
those on questions where a partner waits. The two parties to each
payment stamp it with both sets of counts. The experiment supplies
publication after each run. Each home sends its set of reports to
its neighbours on observed load contacts, repeating to agreement.
The [reader](echo.py) follows each recipient to its next outgoing
stamp in local order. No runtime, publication round or proposal count
enters an elapsed reading.

## 2a · What the holders can predict

Start a trip at any payment by $A$. Stop at the next payment to $A$.
At each intervening visit the holder counts $N$ ready load answers
between receipt and payment. Add the outgoing payment itself to make
$D_h=N+1$ and sum these counts to give $D$. Withhold $A$'s ready
face count $F$ and ready load count $V$ over this trip.

Write $p=\exp(((3+\sqrt5)/2-3)/16)$ and $q=p\exp(-1/32)$ for the
empty and occupied ready probabilities in this upper block. At most
one home has a nontrivial reserve gate. With admission bits omitted,
the individual answers and their joint probabilities coincide under
the two rules. The holder's three outgoing transfers each have
probability $pq/600$ per proposal. The direction is uniform given
payment and independent of the preceding counts.

Divide the following probabilities by the total payment probability
$d=pq/200$. The ratios for a holder load mark, a face mark at $A$
and a load mark at $A$ are

$$u=.065q/d=13/p,\qquad f=p/(16d)=12.5/q,\qquad v=.065p/d=13/q.$$

A face mark at $A$ and a holder load mark cannot coincide. Ignore
questions making none of these marks or payments. A holder mark or
payment ends a gap. Each gap gives a geometric number of face marks
with mean $\rho=f/(1+u)=.9227543$. The type of its ending and the
next payment direction are independent of this count. Thus even given
the route and all the $D_h$, the generating function of $F$ is

$$\mathbb E[t^F\mid\text{route},(D_h)]=(1+\rho(1-t))^{-D}.$$

Its mean is $\rho D$, its variance is $\rho(1+\rho)D$ and the chance
of zero is positive for every finite trip. The stop after 48 payments
selects on route length alone. A cut on elapsed marks would require a
different calculation.

The load clock has coincidences. If $A$ and the holder are neighbours,
their common load question gives joint marks at rate
$w=(.65/30)pq/d=13/3$. Otherwise $w=0$. Each of the $N$ holder marks
contributes a mark at $A$ with probability $w/u$. Add an independent
geometric count of mean $(v-w)/(1+u)$ in each of the $N+1$ gaps.
Sum over the visits. The two clocks are scored separately. They need
not be independent.

## 2b · Timing on shared routes

The [calculation](echo_clocks.py) uses 32 training releases per rule
to learn the contacts and to estimate $\rho$ by total $F$ over total
$D$ on two-transfer trips. Duet gives $.9285\pm.0170$ on 512 trips
and Duet Shared gives $.9331\pm.0164$ on 497. Keep 64 other releases
per rule for the test. Origin alternates between 0 and 13 within
each group. Every departure starts a clock. Of 3,072 starts per rule,
1,006 and 996 respectively have no return by payment 48. The table
uses all completed trips, including nested trips.

| Transfers | Duet trips | Mean $F-\rho D$ | Duet Shared trips | Mean $F-\rho D$ |
| --- | ---: | ---: | ---: | ---: |
| 2 | 979 | −.17 ± .17 | 1,049 | −.08 ± .18 |
| 4 | 243 | .01 ± .58 | 199 | .41 ± .64 |
| 5 | 59 | −.92 ± 1.37 | 59 | −2.29 ± 1.79 |
| More than 5 | 785 | −.86 ± 1.31 | 769 | 1.92 ± 1.49 |
| All | 2,066 | −.44 ± .56 | 2,076 | .65 ± .62 |

Errors are one standard error across independent releases. For a
ratio of totals $Y/X$ use the sample deviation of $Y_i-(Y/X)X_i$
times the square root of the number of releases divided by $X$.
This keeps overlapping trips together. Replacing $\rho$ with the
direct calibration gives mean errors of $-.99\pm1.74$ and
$-.35\pm1.69$, including the calibration error in quadrature.

For two transfers, group the first holder's counts at $N<12$ and
$N\ge12$. For four, group the middle visit the same way. These
are observed waits. No one chose a delay.

| Trip and group | Duet error | Duet Shared error |
| --- | ---: | ---: |
| 2 short | −.01 ± .13 | −.12 ± .12 |
| 2 long | −.40 ± .35 | −.02 ± .40 |
| 4 short | .07 ± .68 | .09 ± .74 |
| 4 long | −.08 ± .93 | .74 ± .91 |

| Clock check on all completed trips | Duet | Duet Shared |
| --- | ---: | ---: |
| Zero face counts per 100 trips, observed and predicted | 3.58 and 3.25 | 3.18 and 3.34 |
| Mean squared face error divided by its predicted variance | .959 ± .041 | .969 ± .046 |
| Mean load error | −.62 ± .59 | .35 ± .54 |
| Mean squared load error divided by its predicted variance | 1.008 ± .038 | .967 ± .032 |
| Face log score gain over knowing only the route, nats per trip | .959 ± .030 | .971 ± .024 |
| Load log score gain over setting $w=0$, nats per trip | .0196 ± .0036 | .0220 ± .0035 |

The route alone gives one geometric count of mean $f$ per holder.
Keeping the holders' marks improves prediction. For load counts,
retaining shared questions helps even after fixing both marginal
rates. A separate [Duet archive](../../openwave/row_04/pulse.py)
stops on return to 0 after a visit to 19. Its 84 complete trips
give 16,468 face marks, 18,303 holder counts and three zero readings
against 2.65 expected. Its total log gains are 99.21 and 2.16 nats.
It supplies a single release.

This explains the timing distribution without a further flight
interval. A positive fixed minimum in face marks would exclude
zero readings. The result leaves continuous proper time open.
[Returns via named destinations](RANGES.md) test a different
question about distance.

## Replay

Run from the root with NumPy 2.3.5 and SciPy. Use a fresh directory.
The first command writes compressed records and a manifest of raw
digests. The replay derives each offer, readiness answer and payment
independently in the invariant upper block. It also checks every
return against a separate forward scan. The decisions about routes
and clocks use the reports alone.

~~~sh
python -m model.candidate_laws.duet.experiments.duet_shared.pulses native
python -m model.candidate_laws.duet.experiments.duet_shared.echo_clocks native replay
python -m model.candidate_laws.duet.experiments.duet_shared.echo_clocks native train
python -m model.candidate_laws.duet.experiments.duet_shared.echo_clocks native test
python -m model.candidate_laws.duet.experiments.duet_shared.echo_clocks native archive
~~~

Seeds 261001000 through 261001199 give 2,065,746 comparisons. The
manifest includes the input file digests. Its SHA-256 for the recorded
run is `8849edec1a8aeb76e6463310b64b6fa8184d8a68c75f3bcce0442b3bf340a7c1`.
The direct calibration has SHA-256
`4b93153815a48a11179cc4960974fe62cd769fec90a801fb460ba6c6a1509a12`.
The separate Duet archive has SHA-256
`d701b25e7b42d9d9d0717b35c176479659b748cb989ecef9a085510759f2e5db`.
