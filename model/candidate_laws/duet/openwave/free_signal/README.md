# What two probes remember

Can observers 6 and 15 detect the orientation of an earlier cancellation
without a charged traveller coming to them? Can observers 1 and 11 still
identify both original signs after all cancellations?

**Both comparisons work on Duet L0.** The first is statistical. Even
without prices or notices of successful releases, the sign changes
the response at 6. The second is exact. [Two local sums](TWO.md) at
either reader determine the other's reports at stability. This works
even if the signs met different partners.

| Question | Preparation and reading |
|---|---|
| [Phase at the other pair](DETECTOR.md) | Prepare a cancellation and leave the next contacts to Duet. Use tag 0 minus tag 3 at home 6. |
| [Independent test](BLIND.md) | On new trials give 6 and 15 only the local settings, replies and transfer flags needed to use a fixed calibration. |
| [Which signs agreed?](SETTLEMENT.md) | Let both pairs move without prescribed contacts. Look at the late reports at 6 and 15. |
| [What else survives?](TWO.md) | With four possible openings, use the two reports at 1 to predict six reports at three other homes. |
| [Where did the signs start?](CLASS.md) | Drop the location labels. Ask which openings still agree on all twelve late sums. |
| [Independent local starts](DELIVERED.md) | Wait until each reader receives a certificate on its own clock. |
| [Can a charge distinguish identical sums?](ACTIVE.md) | Test movement against two histories with [identical passive readings](PASSIVE.md). |

## 1 · Writing the signal

The two signs at 0 and 10 are $s,-s$. The two at 15 and 6 are $t,-t$.
A sign denotes a deviation from a single load. Initially all edges are
blank. In **half** units 0 has ten, 1,5,19,14,6,15 have seven each and
the other homes have six. See [the executable preparation](start.py),
[all four arms](start.json) and [the repair rule](../../SPEC.md).

For the phase experiment only, supply the successful moves
0→1→5→19→14 and the strict contact 14–10, repeating each question
through any refusals. Set the upper hands on this route by reversing
the successful turns from tag 4. On a fresh link, the upper block
only acquires a scalar from readiness, the strict sign and the work
filter. Backward transport therefore makes every approved tag 4 with
probability one. The checker sums all work and refusal branches. It
also checks a history with a refusal at every step. The probes have
no contact during this preparation and their hands can be set at the
opening. The two signs of the writer use calibrated initial hands.
After the strict contact all hands except 15, and all prices, agree
between the two arms.

Just before the strict contact every face is stable. Immediately
afterwards the only profitable question is on face 9 with signed sum
$3s$. Its five participants are 5,10,14,15,19. It pays one unit.
The only profitable face is now 5, with sum $-3s$, paying one more
to one of 0,1,5,6,15. This changes the 6–15 entry from zero to $-s$.
Neither payee matters to the edge result. These predictions assume
the probes have had no intervening approved load contact.

Five signed moves including cancellation are minimal for two
successive releases **in this construction**. With one writing pair,
blank edges and no prior face payment, concatenate the positive path,
the meeting and the reversed negative path. For lengths 1 through 4
there are 60, 180, 540 and 1,620 oriented walks, allowing every start,
retreat and even unfunded move. There are 0, 0, 120 and 360 choices of
a first release. None leaves a second one. This proof does not cover
additional writers or earlier payments.

## 2a · The next comparison

Set $t=1$. Give 6 upper hand 4 and 15 an equal superposition of
components 0 and 3 with uniformly randomized phase $i^k$. Randomize
$s$ independently. Supply one face 4 question as a common marker.
Its edges are blank. It meets the strict pair at 10 and includes both
probes. Count even a refusal. From then on use the ordinary lottery.

Stop at the **first jointly approved load question involving either
probe**, even if the comparison cannot be funded. For the first
analysis retain a meeting of 6 with 15 only when both have at least
seven halves. The same contact is then affordable with either sign.
All misses have zero score. Until the stop, every other home is a
single. Nothing charged can travel from the writing pair to the
detecting pair in that interval. Faces overlap and may carry classical
information. A participant with the complete record can read much more
than the tag score uses.

The [conditional calculation](DETECTOR.md) uses all of 15's ready
answers through the terminal one. The marker is question one on this
clock. A wait at a neighbour leaves a ready mark at 15 if it answered
ready itself. After the two releases the predicted signed quadrature,
normalized by the sum of squared visibilities, is $\sin(5/18)$.
The predicted phase is $5/18$ radians after folding by the writer
sign. Both predictions are zero before the second release.

[Lottery](lottery.py) · [Counts and replays](lottery.json) · [Absolute rates](rates.py)

| Releases by the retained meeting | Meetings | Predicted signed quadrature | Observed ± one conditional standard error | Phase removed |
|---|---:|---:|---:|---:|
| None | 79,230 | 0 | .0028 ± .0071 | −.0098 |
| One | 10,419 | 0 | −.0202 ± .0202 | −.0165 |
| Both | 1,751 | .2742 | .2688 ± .0499 | −.0362 |

Of 524,288 openings, 432,888 missed. The last group averages 5.908
questions and 5.306 ready replies at 15. Its measured angle is .2826.
Removing the link phase from the detector retains the bills.
Averaging **all** funded meetings without distinguishing arrivals gives
.0049 ± .0066. The first two stages dilute the response. The unnormalized
score across all openings is .000407 per opening. A separate
[price-blind analysis](REFERENCE.md) and [new sample](BLIND.md)
use the addresses 15 actually heard.

The simulation samples the two diagonal readiness sectors at 15 as a
mixture only to generate reply histories. It updates both likelihoods
and reconstructs the **coherent** filtered hand for the terminal tag.
It samples that tag from the work-summed detector, separately from the
forecast. Twelve histories covering both signs and all three arrival
stages are replayed through the native operations. The check compares
the prices, marks and terminal distributions, with probability tolerance
$2\times10^{-12}$. Errors in the table condition on the pre-tag
histories and average over the randomized setting and tag. For visibility
$A$, the second moment is $2|A|^2(P_0+P_3)$ since the two-tag sum is
independent of $k$. Subtract the squared conditional mean before
summing variances.

## Predicting an absolute frequency

Restrict to the event that no ordinary reserve transfer has occurred
before the shared approval. Both probes must still have at least seven
halves. For a fixed readiness sector let $p_i$ be the ready probability
at each home. Ignore proposals that leave the prices and release stage
unchanged. In units of one lottery weight out of 1,200, the rates are

$$
a=25\prod_{i\in F}p_i,\quad
b=26\sum_{ij\ \mathrm{touching\ a\ probe}}p_i p_j,\quad
v=2\sum_{i\to j\ \mathrm{funded}}p_i p_j.
$$

Here $F$ is the next profitable face and $a=0$ after both payments.
The five edges in $b$ include the test edge once. The sum for $v$ is
directed. Count an approval now with probability $26p_6p_{15}/(a+b+v)$,
then recurse for each possible payee with weight $a/[5(a+b+v)]$.
Average the two initial sectors equally, summing over the marker. The
three expected counts before any transfer are 73,581.2, 8,828.3 and
1,197.9. The observations are 73,523, 8,690 and 1,219. In particular
the probability of an eligible meeting after delivery is **at least
.00228478** even before counting histories with transfers.

## 2b · What can be inferred about a field?

The marker and shared offers give causal comparisons. The experiment
supplies the L0 contacts, readiness rule, initial hands, stochastic
settings, detector bases and coupling. It measures no physical length
or common elapsed time. Neither the path count nor the number of
lottery draws is a travel time.

For OW-08 the first pair disappears and a separate pair detects an
orientation. The writing left five units of edge cost. The observed
payments also draw on this store. Electric identity, free radiation
and two- versus three-photon channels remain open. For OW-29 the
[paper's paired equations](../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1509)
and [scaled Gauss implication](../../../../../Lean/Screen/ScaledMaxwellStability.lean#L320)
would preserve the signed face sum under zero-boundary current on
that cell. Here each release changes it by five. The
[longitudinal current](../face_signal/GAUSS.md) and a phase response
to signed crossing work both fit. Neither transverse polarization nor
propagation at a calibrated speed follows.

Run the following at the repository root with the Duet dependencies.

```sh
python -B -c 'from model.candidate_laws.duet.openwave import free_signal; free_signal.verify()'
python -B -m pytest -q model/candidate_laws/duet -k free_signal
```
