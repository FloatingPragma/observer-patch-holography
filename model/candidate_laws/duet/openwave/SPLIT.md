# Can two receivers distinguish a whole passage from two halves?

The [two payment comparison](CHARGE_UNIT.md) tests a fractional
reading against a mixture of whole passages.

## Predictions fixed before running the comparison

Follow one sign from 0 to 19 or 17. Use the five-home cut
$R=\{0,1,2,3,4\}$. The two outward gates are 1–5 and 4–7.
Both receivers test a positive probe starting inside $R$.
In the same trial, record whether each next outward offer goes
through when both endpoints answer ready. Count refusals.
Compare with the same experiment at zero and two departures.

For a positive source predict just one open gate at probe reserves
3.5 and 4. A signal of half strength on both gates would close both
at 3.5 and open both at 4. At 4.5 predict motion at both gates and
payments 1 and 3 in some order. Reverse the source, retaining the
same probes. Predict 1 and −1. Test the return phase on the same
two probes and undo the displacements to check the refunds.

The competing half reading is a change of the response at a gate.
The comparison leaves open how such a response could be produced
and whether the observed unit is electric.

## 2a · Two readings on one trial

**A positive departure blocks just one probe at reserve 4.**
At higher reserve the price records say which gate the source used.

[Executable](split.py) · [Receipt](split.json) · [Phase calibration](WORK_PHASE.md).
These are calculated probabilities. A matched record can be as rare
as $10^{-30}$ per opening, below $10^{-38}$ with the extra selections
for the phase test.

| Source | Probes moving at 3.5 | At 4 | At 4.5 | Gate payments at 4.5 |
| --- | ---: | ---: | ---: | --- |
| Absent | 2 | 2 | 2 | 1, 1 |
| Positive through 1 | 1 | 1 | 2 | 3, 1 |
| Positive through 4 | 1 | 1 | 2 | 1, 3 |
| Two positive | 0 | 0 | 2 | 3, 3 |
| Negative through 1 | 2 | 2 | 2 | −1, 1 |
| Negative through 4 | 2 | 2 | 2 | 1, −1 |
| Two negative | 2 | 2 | 2 | −1, −1 |
| Hypothetical positive halves | 0 | 2 | 2 | 2, 2 |

The last line changes the signal supplied to the detector. It extends
the response $W=1+2x$ to $x=1/2$ on each gate. Both ends must be
able to pay $W/2$ above the floor of 3 when $W$ is positive. The
target is always funded. A blank entry and blank gate together cost
2. A single odd crossing costing 2 is a hypothetical comparison.

## 1 · Preparation and controls

Use L0, blank edges and $e_4$ hands. Put positive probes at 2 and
3 with reserve $q+1/2$ and use reserve 19 elsewhere. Start one
source of sign $s$ at 0. All other loads are single. Give 0 ready
load questions with 1 then 4. Retain either a transfer followed by
a quiet comparison, or a hold followed by a transfer. For zero
sources omit both questions. For two sources start one at each of
1 and 4 and omit both questions. Match a ready face comparison
of 0 through 4 with payee 0. It is stable.

Use two lists of later questions. Write $(i,j,k,r)=(1,5,19,2)$
on the left and $(4,7,17,3)$ on the right.

1. Give $i,j$ then $j,k$ the settings for a forward move of $s$,
   both ends ready. On an empty arm each is quiet. The active arm
   reports arrival at $k$.
2. Require setting 0 at $i,j$ with both waiting. It connects the
   arrival to the test without ticking either clock. Next the
   positive probe moves from $r$ to $i$, paying one across the pair.
   For all new singles so far retain work 3 and phase 4.
3. At $i,j$ require the moving setting with both ready. Count every
   outcome of this comparison. For the one-source tests $i$ and $j$
   now report ticks 5 and 3 on **both** arms, whichever the source used.
   With zero or two sources they report 4 and 3.

Each home matches its questions from the opening through its
last listed contact. Sum over proposals that touch no home still
required. Divide each setting weight by the probability of touching
any remaining participant. The disjoint lists give 252 orders
through the two offers and 924 with returns. The program sums these
orders by the number of questions already counted in each list.

## 2b · What the observers can reconstruct

Join the prefixes just before the two tested offers, including both
probe entries. These define a consistent causal cut. Address 19 or 17
reports the source's arrival. Its later questions are unrestricted.
The test makes no claim that the sign is still there at a common
time. The probes are internal to $R$ through their entries. The
guard contacts 0–6, 2–9 and 3–8 have no prior crossing. Thus
$(W_L-1)/2+(W_R-1)/2$ at adequate reserve measures the **loss** of
signed load from $R$ before the probes cross, retaining the opening
offset. The [cut argument](CUT.md) applies the
[Gauss continuity lemma](../../../../Lean/EventAlgebra/ObserverProtocol.lean#L181)
and the [regional theorem](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L346).
Every admissible odd probe reads an integral contrast on this law,
since a load transfer adds an integer and a face adds an integer
circulation to initially blank edges. The two-gate sum needs the
three guard readings to use it as the full cut.

### Independent return reading

At $q=4.5$ also retain work 3 and phase 0 on each outward transfer.
Now reverse each probe with both ends ready. Retain work 3 and read
the probability of phase 0 on the new single at $j$. The forward
probe itself contributes −1 to the signed edge. The
[phase calibration](WORK_PHASE.md) therefore uses incoming values
−1 on a blank gate and −2 after a positive source. The intermediate
comparison supplies −1.5 to the same continuous link response.

| Incoming signal before the probe | At 5 | At 7 |
| --- | ---: | ---: |
| Blank | .760511 | .405885 |
| Hypothetical half | .782631 | .449977 |
| Whole positive | .799070 | .494545 |

With one positive source, the left route has conditional probability
.354130 after these selections. The joint probability of two zeros
is .357771. The indicators have covariance −.000781929. A mixture of
the two whole routes explains it exactly. A fixed pair of half
signals with independent receiver answers would give zero covariance.
Single phase outcomes overlap. The phase test distinguishes
distributions, while the work readings distinguish individual trials.

Each return refunds its corresponding outward payment. The program
also verifies a positive continuation reversing the entries and
source displacements. It restores the loads, signed edges and prices.
The hands and recorded history can differ. No score conditions on
that continuation.

### Would receipts from separate departures pass?

Repeat the positive one-source comparison at 4.5, giving **both** 19
and 17 one extra half at the opening. An active arm now leaves
reserve 19 at the outer gate, just like a quiet arm. Both gates have
prices (4.5, 19) and ticks (5, 3) on the test. Withhold the common
prefix and take the left and right receipts from independent trials
with these same conditions. The measured work totals four exactly
when the two departures used the same route. For left weight $p$
the pass probability is $p^2+(1-p)^2$.

| Selection | Left weight | Separate trials passing | Shared trial passing |
| --- | ---: | ---: | ---: |
| Both offers | .503628 | .500026 | 1 |
| Through both return tags | .354130 | .542556 | 1 |

In the last line, among passing pairs, two final phase zeros have
probability .364139 across independent trials and .357771 within a
single trial. Their supports overlap. Even restoring the route name
leaves same-route substitutions possible. The common face comparison
and both branches of its actual history establish the shared cut.
Reproducing the same numbers on two independent copies establishes
only compatibility. The receipt reports these conditional predictions
under `separate_departures`.

**OW-01.** This supports measured transfer in signed units. The
integer alphabet remains supplied. A half-valued response passed to
the detector does not produce a fractional excitation. The
[whole-charge theorem](../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L724)
requires the physical electric generator and colour-neutral action.
The [measured link](CURRENT.md) has a different generator with an
unresolved common shift. Identifying the electric unit and excluding
every isolated half-charge remain open.
