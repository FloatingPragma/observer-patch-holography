# Do two clocks change at the same rate?

**On the same shared questions, adding half a unit to each reserve
changes two clock readings by different factors.** Observer 0 counts
ready answers. Observer 6 infers a phase from the chance that a
signed load returns. Ordinary local filtering predicts the difference.

| Reserve after launch | Ready fraction at 0 | Phase magnitude at 6, radians per shared face question |
| --- | ---: | ---: |
| 3 | .97640983 | .05361902 |
| 3.5 | .94636886 | .05194195 |
| Second divided by first | .96923323 | .96872239 |

[Calculation](phase_lapse.py) · [Predicted probabilities](phase_lapse.json)
· [Clock started by transfer](CYCLE.md). From the repository root run

~~~sh
python -B -m model.candidate_laws.duet.openwave.phase_lapse
~~~

## 2a · Compare the same questions

Use the [balanced launch](RETURN_MEMORY.md) with the opposite sign
at 13. Set the opening reserves of 0 and 6 to $Q+1/2$, where $Q$ is
3 or 3.5. Match their common first transfer 0→6 and phase answer 4
at 0. Sum its work answers. Use both signs. At launch 6 receives
the triplet from the ground input at 0. The sharp answer at 0
leaves it in the upper doublet.

1. On the next $n$ questions touching either home require a face
   containing both. Keep **all** answers. Home 0 measures its
   ready fraction across repetitions, before any later selection
   on answers. Home 6 counts questions, including waits.
2. Require the next two proposals touching either home to be
   the 0–6 load settings for hold and refund in that order.
   Count a success only if both actions occur. Each home can
   identify both actions and the return of its half payment.

The only nonzero edge is 0–6. The two shared faces have absolute
circulation one. The executable checks all payees and sums the
32 answer patterns of each face at the first question. The face
is stable whenever all five are ready. An incomplete comparison
also leaves prices and loads unchanged. Outside proposals cannot
change the ledger here. The code exhausts their all-ready actions
before and after launch. Unobserved answers away from 0 and 6 have
total weight one. This argument is specific to these preparations.

Let $F_n$ be the chance of both actions given the launch and proposed
settings. Keep all failures. A proposal touches 0 or 6 with
probability $5/24$. Among these proposals the shared faces together
have probability $1/5$ and each specified load setting $13/250$.
Thus the joint yield per opening is the tagged launch probability
times $(1/5)^n(13/250)^2 F_n$.

## 1 · Why the rates differ

Write $d$ for upper readiness at 0 and $p,q$ for the two triplet
readiness probabilities at 6. They are $e^{(g-Q)/16}$ for the
respective scores $\gamma,0,1$ in the [specification](../SPEC.md).
On 0's block the question is scalar. At 6 summing the two answers
preserves the populations and multiplies the excited-to-ground
coherence by

$$
z=\sqrt{(1-p)(1-q)}+\sqrt{pq}\,e^{-i/16}.
$$

Each retained ready answer advances that phase by $-1/16$ and
each wait leaves it unchanged. The modulus of $z$ is .996846 or
.997342. The angle of the sum depends on both weights. In contrast
the **mean ready fraction at 6** changes by exactly the same factor
as the one at 0. Both $p$ and $q$ acquire that same factor.

Let $a$ be the launch ground weight and $b=1-a$. The first action
applies one further ready filter and the inverse launch turn. The
second reads out the result. The [refund calculation](RETURN_MEMORY.md)
then gives

$$
F_n=d^2\left[q(ap+bq)+(p-q)\big(a^2 p+b^2 q+
2ab\sqrt{pq}\,\Re(e^{-i/16} z^n)\big)\right].
$$

The checker independently evaluates the native branches for every
count of ready answers at 6. Orders at a fixed count give equal
weights because the filters commute. It sums with binomial
multiplicities. Other face answers can be represented by any choice
when computing 6's contribution. On its upper block 0 has the same
next ready probability after every such history.

## 2b · Infer the phase from motion

Take differences $D_n=F_{n+1}-F_n$. They obey

$$D_{n+2}=2\Re(z)D_{n+1}-|z|^2D_n.$$

Use $F_0$ through $F_4$ to solve for both coefficients. The angle
magnitude is $\arccos(\Re(z)/|z|)$. It agrees with the instrument
within $2\times10^{-8}$ radians. Reserve $F_5$ and $F_6$ for the
prediction. Both withheld differences agree within $10^{-13}$
for both load signs and both reserves. The absolute phase orientation
is invisible here. The [oriented experiment](MOVING_DIAL.md) uses
an additional reference.

The interval check on the exact formula places the difference
between the ratios in $(.00051084,.00051085)$. At six face
questions only about four in a billion openings give a scored
success. Inferring the frequency from small differences is sensitive
to sampling errors. The recurrence checks the calculation. No
sampled release is claimed to resolve these ratios.

**OW-03, OW-21 and OW-27.** This excludes identifying both ratios
in the table with one clock factor. A reconstruction allowing
stochastic clocks and instrument response survives. The
[upper-only archive](../geometry/CLOCK.md) supplies no such triplet
phase. Independent rest energy, gravitational redshift and common
spacetime calibration remain open.
