# Which sign travelled from 0?

**With every signed label and turn setting hidden, a reader using
the motion logs and the two terminal bits gets 128 of 192 fresh
launch signs right.** A separate test of the *pairing* gives an
evidence factor of 204.65 against the model where both travellers
use the same turn response. This narrowly clears the fixed 200
threshold under the stated calibration. It does not establish
a physical unit of charge or the radiation from annihilation.

[Decoder](conjugates.py) · [Independent calculation](conjugate_check.py)
· [Fresh panel](fresh.json.gz) · [Generator](fresh.py)
· [Matched control](JOINT_SIGN.md) · [Displacement](KICK.md)

## 2a · Blind the records

Use the [free 0 and 13 opening](../frames/FREE.md) on L0. Give
all homes reserve 8.5, upper hand $e_4$ and blank contacts.
The two signs are opposite, with their launch assignments reversed
on alternate releases. Use the ordinary lottery to cancellation
and face stability. Deliver all twenty lists. Each traveller counts
the ready answers of its current holder, switching after every
move. Each counts the final shared approval. Waits stay on the
lists. The clocks are used for the [position comparison](KICK.md).

For each traveller give the reader the two addresses on each
approved odd load comparison and whether it moved or held.
A move writes the two extra answers on the new single. Give both
meeting addresses, in order of the arriving travellers, and
one bit from each detector. The bit records whether the phase
answer on the *other* end was 4. Stop reading there. Withhold the
release index, signed loads, seams, all orientation settings,
intermediate detector values, work answers and native probabilities.
The estimator processes one pair at a time. Only the audit uses
the launch labels, actual strict setting and native probabilities.

Use the [four tables at home 0](../frames/FREE.md) and the
[controlled assignments](INCIDENCES.md) on all sixty ends.
Neither calibration uses free terminal tags. The common
alphabet, calibrated pulses, preparation, sign convention and
detectors are supplied. The answer tests whether that local
description predicts both records after free transport.

## 1 · How motion predicts a turn

At an approved odd contact write $m=1$ for a move and 0 for a hold.
With response $s$ use the local turn of sense $s(1-2m)$. This
follows by splitting the odd total. For a double retaining the
extra unit means winning the local choice. A vacancy stays put
when its neighbour wins. Thus the [native law](../../candidate.py)
gives $s=+1$ for the double and $-1$ for the vacancy.

Apply the calibrated turns in order to each launch column.
The carried sign remains in the upper doublet until cancellation.
Its link and filters contribute only scalar factors. Measurements
on a displaced single can affect later offers and prices, but
they do not modify the carried ray at a given motion history.
At cancellation the strict minus is common, the hands exchange
and the two phase bits are independent **given** the setting and
history. The choice is fair given the approved terminal contact.
Eligibility checks both branches and readiness precedes the
turn. There is no selection on later records or completion time.

Let $p_{i,s,t}$ be the tag probability at the end of journey $i$
for response $s$ and final local sense $t$. Apply the final turn
and the calibrated row to obtain it. With $B(p)=(1-p,p)$ the
four joint probabilities for assignments $s,r$ are

$$
 L_{sr}=\tfrac12\sum_{t=\pm1}
   B(p_{0,s,t})\otimes B(p_{13,r,-t}).
$$

Only **one** final setting is averaged. Guess the sign at 0 by
which of $L_{+-},L_{-+}$ gives the larger mass to the observed
cell. Keep ties within $2\,10^{-8}$ undecided. This is an
equal-weight decoder. Launch order and the effect of neutral
readers on future paths could give different conditional odds.

## 2b · A test for opposite responses

The two individual marginals of $P=(L_{+-}+L_{-+})/2$ are exactly
the same as those of $(L_{++}+L_{--})/2$, for every motion prefix.
Only their joint probabilities distinguish these balanced models.
The [two-route control](JOINT_SIGN.md) exhibits the difference
with native comparisons. The stronger null here permits **any**
mixture of $L_{++}$ and $L_{--}$, even one chosen after seeing
the motion prefix or earlier releases. These are alternative
responses of the carried hands on the same movements. No claim
is made that equal loads would cancel.

For each prefix choose four nonnegative weights $w_z$ before
using the two answers. The decoder uses rounded, capped ratios of
$P$ to the common mixture maximizing its expected log likelihood
under $P$. The numerical optimization affects sensitivity only.
Let $U_{sr,z}$ round the predicted cell mass plus $10^{-8}$ upward.
Use the factor

$$
 F_z=\frac{w_z}{\max_{s=\pm1}\sum_j w_j U_{ss,j}}.
$$

If the common conditional cell probabilities are within that
allowance of the calibrated predictions, $E[F]\le1$ for either
response and any mixture. Conditioning successively, the product
has mean at most one. Thus its chance of reaching 200 at the
fixed end is at most .005 under this null. No equal-weight
posterior assumption under the opposite model enters this bound.

The allowance applies to each complete conditional joint cell.
It is numerical, with no provision for unknown physical detector
drift. The [160-bit check](conjugate_check.py) builds both signed
products directly from the upper projectors for each journey.
It verifies all four models against the calibrated joint cells
within $10^{-10}$, checks the normalized weights under both
inflated common laws and encloses the final product above 200.

### Results

| Panel | Moves | Holds | Correct | Log factor against common |
|---|---:|---:|---:|---:|
| Earlier 96 | 3,357 | 3,323 | 63 | 3.896 |
| Earlier 48 | 1,377 | 1,429 | 34 | 1.297 |
| Fresh 192 | 5,625 | 5,582 | 128 | 5.321304 |

The first two panels were exploratory. Before generating the
third panel the decoder, comparison, threshold and launch indices
144 through 335 were fixed. All 192 completed. The primary result
uses the new panel alone. Its 128 correct decisions comprise
69 of 96 doubles and 59 of 96 vacancies at 0, with no ties.
The factor 204.650485 applies to the joint model test, independent
of any proposed success rate for guessing individual assignments.
The secondary comparison with an independent fair turn on each
odd approval has log factor 28.58.

Other responses can fit. For example, a rule pairing the two
orientation conventions by route could agree on paths where it
makes the same assignments. The comparison shows an observable
relative sign under the stated controls. It does not derive
the sign rule independently of the specified load split.
For OW-08 the identity, spectrum and energy of an outgoing
radiation signal still need their own comparison.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.conjugates
python -B -m model.candidate_laws.duet.openwave.radar.conjugate_check
python -B -m model.candidate_laws.duet.openwave.radar.fresh
~~~

The last command regenerates all 192 releases and compares the
uncompressed bytes with the committed archive.
