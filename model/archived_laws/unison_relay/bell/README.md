# Can two observers distinguish a shared quantum pair from exchanged hands?

**Relay's separate hand measurements cannot give the singlet
correlations in this test.** Even if each observer could choose
any of the twelve port directions, a shared preparation followed
by independent local measurements on the present hands falls
short. This is a finite constraint on that route. No sphere has
been scored here as a Bell experiment.

Use one port from each opposite pair. There are six settings per
observer. On a common icosahedral frame, one comparison of 36
correlations tolerates more uniform loss of contrast than any
four-setting CHSH comparison on these ports.

| Observable target under uniform loss | Smallest visibility above which this test excludes local responses |
|---|---:|
| Best port CHSH comparison | 0.854102 |
| Weighted sum over six axes per observer | **0.778391** |

The second threshold is exact for the entire singlet table of
these directions with unbiased binary outcomes. At visibility
0.8 the strongest port CHSH value is 1.8733, below 2. The
weighted sum is 36.9994, above 36. These are expectations, with
no finite sample claim.

[Integer certificate](certificate.py) · [Lean row bound](Ports.lean)
· [Tests and comparison with records](test_ports.py) ·
[Cell proposition](../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1585)

## 2a · What the receivers in Relay actually see

On the [settled L0 encounter](../latency/phase/README.md)
202612564 the first contact on write three at 9 and 18 gives
words 58 and 22. Both signs are minus. Reversing the preparation
phase at 0 flips only the sign at 18, and reversing at 18 flips
only the sign at 9. Each home uses $\pi/(6\ln3)$ per active write.
The two loads have just met each other. A phase chosen before
transport changes the preparation. Nothing here supplies two
independently chosen settings after separation.

There is a structural reason to look beyond exchanging hands.

1. [Weave](../../unison_weave/law.py) starts every hand in its
   own five-component preparation. [Spindle](../../unison_spindle/law.py)
   rotates it separately. The [basis](../../unison/versions.py)
   depends on home parity. Relay inherits those operations.
2. Conditional on the earlier transcript, the current and
   comparison parameters, [Relay](../law.py) applies one turn
   per hand, then, on a transfer, exchanges the two hands with
   one transport matrix on each. Every output hand still comes
   from a single input hand. A sign read uses its own Born
   probability and resets that hand. Induction preserves a
   product of hands conditional on the common preparation and
   previous records. Averaging can correlate the results.
3. Give two separated observers arbitrary local binary questions
   after this preparation. Require the distribution of the
   shared information to be independent of their settings.
   Require each outcome to be independent of the other setting
   and outcome given this information and its own setting.
   Include every trial, with a predetermined treatment of
   missing readings. The responses are then a mixture of local
   sign tables. Private randomness can be sampled in advance
   for each setting without changing any of these probabilities.

This argument permits classical feedback and any earlier common
causes. It does not cover joint comparison during a later
interaction, choices that influence the other receiver through
repairs, or a different encoding of the two observers. It is
stronger than observing that final records are classical.
The [separability theorem](../../../../Lean/EventAlgebra/ProductSplitSeparability.lean)
likewise depends on a specified split. The [saturation theorem](../../../../Lean/EventAlgebra/TsirelsonSaturation.lean)
provides a quantum witness under different preparation hypotheses.

## 2b · A test on the geometry the cell already has

Use ports 0, 1, 4, 5, 8 and 9 in the order of the
[cell implementation](../../chime/ports.py). Let $N$ be their
six unit vectors as rows. Their Gram matrix is
$G=NN^\top=I+S/\sqrt5$. The symmetric matrix $S$ has zero
diagonal and signs off the diagonal. The conjugate frame used
for the doublet reverses $S$. Both satisfy $S^2=5I$.
The two observers must agree on the frame before collecting
outcomes. Reverse the second sign so the ideal singlet
correlator is $G$. Write $C_{ij}$ for the mean of the sign
product given settings $i,j$ after that reversal.

Set $W=I+3S$ and score $\sum_{ij} W_{ij} C_{ij}$. The integer
weights here select a comparison. They do not enter the dynamics.

**Local bound.** For any right sign vector $y$ the best left
answer scores $\sum_i |(Wy)_i|$. The [Lean calculation](Ports.lean)
checks all 64 right assignments for both frames. This sum never
exceeds 36. Averaging retains that bound. The independent
[integer enumeration](certificate.py) checks all 4,096 pairs
per frame and verifies the two distributions below.

**Quantum maximum.** The singlet scores $Q=6+18\sqrt5$.
To see that this is maximal, represent the quantum correlators
as dot products of two lists of unit vectors. For sharp binary
measurements on a common pure preparation these are the vectors
obtained by applying one side's observable, taking real parts of
inner products. Purification and extra orthogonal coordinates
allow mixed preparations and contractions. Both six-row arrays
have Frobenius norm $\sqrt6$. Cauchy–Schwarz bounds the score
by $6\|W\|_2=6(1+3\sqrt5)$.

Equality identifies the table. The largest singular subspace is
the $+\sqrt5$ eigenspace of $S$. Equality forces both arrays to
agree there, so both have the form $NA$ in the chosen frame.
The six unit conditions say $n_i^\top(AA^\top-I)n_i=0$ for the
six direction columns $n_i$. The six matrices $n_i n_i^\top$
span symmetric three by three matrices because their Gram matrix
is $(4I+\mathbf1\mathbf1^\top)/5$, which is invertible. Hence
$AA^\top=I$. This identifies the correlators under the stated
hypotheses. It leaves the microscopic implementation open.

### Two sharp limits on imitation

Among the 52 maximizing local sign pairs, the 12 with
$x^\top y=6$ average to $A=I+S/3$. The 40 with $x^\top y=0$
average to $B=2S/5$. Both have zero single-party means.

* For visibility $v=36/Q$, the mixture $vA+(1-v)B$ equals $vG$.
  Lower nonnegative visibilities follow by adding independent
  random signs. Above that threshold the weighted sum exceeds
  36. Antipodal sign reversal extends the mixture to all twelve
  directions at each wing.
* If every correlator misses $G$ by at most $\epsilon$, the
  score can fall by at most $96\epsilon$ since the absolute
  weights sum to 96. Thus some entry must miss by at least
  $(Q-36)/96=0.1067627458\ldots$ in any local model. For this
  value of $\epsilon$, the mixture $(1-\epsilon)A+\epsilon B$
  attains that error on every entry. This limit allows
  nonuniform errors.

## What would change the choice of law?

[Hensen and colleagues](https://www.nature.com/articles/nature15759)
used a signal indicating a pair was ready before the two setting
choices. Here the corresponding question is whether the repair
itself produces an agreed pair identifier, carries two members
apart and permits independent choices before either outcome can
depend on the other setting. Check actual contact paths as well
as journal imports. [Transfers can outrun the later electric
readout](../latency/README.md). Test the causal separation and
setting mechanism explicitly. Account for missing outcomes,
sampling uncertainty and correlations between trials.

[Cadence](../../cadence/premises.py) evaluates a singlet obtained
by applying its specified channel to a prepared pair, then samples
the joint Born table. This is a useful algebraic control. The
remaining comparison for that route is to read the pair and both
choices in settled histories. For Relay try first to identify a
joint source in its available observations. An additional
single-hand rotation cannot overcome the bound.

The comparison draws on [Pál and Vértesi's work on Platonic
Bell inequalities](https://arxiv.org/abs/2112.03887). Here the
weights and sharp limits are checked for the fixed aligned OPH
frames. The 36 bound concerns mean correlations, so a fluctuation
of an empirical score above 36 alone cannot decide the question.

Run **python -m model.candidate_laws.unison_relay.bell.certificate**
from the repository root for both finite certificates.
