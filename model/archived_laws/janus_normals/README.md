# Janus Normals

**Archived on 29 December 2026.** [Level-indexed repair](../../candidate_laws/level_indexed_repair/README.md) is the OPH reference repair law. The results below belong to this experiment on Janus and its stored spheres. See [the archive](../README.md#janus-and-its-experiments).

**A second reading of activity.** In a [two-stage service](interval/README.md)
the fraction of clear latches predicts the directional response on fresh
settlements. Both instruments use one private gate. They leave elapsed
time open.

**After a reversal, home 0 can predict an exact repeat of the signed direction it received from home 8 if the last question is along that direction's axis.** Home 8 can check the prediction when the reply arrives with home 0's first page. Reading the signal halfway reduces the average response. This is an experimental modification of [Janus v1](../janus/README.md). The [level-indexed experiments](../../evaluation/level_indexed/README.md) use a separate payment rule.

**A simpler rule for the clock comparison.** [Keep the input to the second comparison](rotor/RETAIN.md) and use it as the axis of the last turn. The two collectors identify every source from the signed answers on 20 and 80 homes. The raw reference is stationary through this turn without selecting openings. Reading the next direction still reduces its mean by a factor of three. An independent elapsed time remains open. This service is a separate experiment from the reversal above.

[Scorecard](SCORECARD.md) · [Plan](rotor/PLAN.md) · [Results and replay](rotor/README.md) · [Changing the reference](rotor/ORDER.md)

## Which rule gives that prediction?

**1 · Substrate.** Each home keeps the twelve questions and the same contacts. Its private probe can be perpendicular to two question axes. A tie allows the first report to depend on two earlier signed replies. Among the 19,683 choices on the two tie planes for each oblique input pair, [five preserve the first projection and the length of the qubit response](rotor/README.md#integer-check). Three leave it fixed. The other two give opposite turns of 36 degrees. Removing the tie restriction gives [456 unit tables and 192 distinct responses](rotor/search.py) among all 14,348,907 sign tables in the same three-choice alphabet.

The executable here is the **reversible service**. It uses the [local preparation](law.py), [two reports](rotor/service.py), [return contacts and journal](return_net.py). The Collider and a separate Python implementation settle whole spheres. The sphere, detector, probe weights, allowed answers, orientation, switches and retention rule are inputs. The direction of the turn is a choice. Under the [tested symmetric entropy criterion](rotor/ORIENTATION.md) repeat rates do not select it.

**2a · Observer reading.** Home 0 takes a first reply of its own and reads an incoming page from 8. Two signs already on the pages select what to compare next. Home 0 answers 3 and then 8. The prediction uses the first pages and hides the final question and answer. The [four comparisons](rotor/README.md#2a--what-the-sender-sees) separate reversal from intermediate readout. A classical memory can give the same conditional probabilities.

**2b · Shared history.** Senders 8 and 4 check the full returning prefixes from 0 and 12 on 80 homes. The two collectors compare copies after settlement. The experiment also covers a panel on 20 homes. The [limits on clock comparison](rotor/README.md#2b--clock-comparison-and-limits) matter here. A phase change can count operations under a specified service. An idle interval leaves the same records. The next distinguishing reading would compare a separate local instrument at matched events with independently varied waiting and return paths.

## Other experiments

Each entry below has its own scope. Neither the early controls nor the later construction supply a missing result for the reversible service.

| Test | What changed | What the comparison found |
| --- | --- | --- |
| [First tie rule](RESULTS.md) | Change the sign only on a tie with the current answer | Exact repeats survive and the tested qubit calibration fails. |
| [Paired rule](PAIRED.md) | Change the sign on either tie plane | A turn preserves one projection and loses contrast. |
| [Direct return](RETURN.md) | Bring the sender’s first answer into the comparison | A component reverses on 80 homes. The smaller panel leaves the sign unresolved. |
| [Middle question](SETTINGS.md) and [phase difference](PHASE.md) | Disclose a question but hide its answer | A rule blind to the question and one reusing an identical phase miss different readings. |
| [Changing reference](rotor/ORDER.md) | Let the middle answer provide a second axis | Two additional probe bin draws suffice for exact composition in the stated class. Senders can distinguish the order. |
| [Oriented return](rotor/SECTORS.md) | Choose the nearer reference sign from the initial pair | The two sector responses permit one modular interval. Changing the reference sample changes its numerical value. |
| [Early inputs](rotor/EARLY.md) and [five-home circuits](rotor/LOOPS.md) | Read the first influence before the return | All 71 links are identifiable. A full early turn leaves no time for travel if both inputs must arrive first. |
| [Arrival](rotor/ARRIVAL.md) | Omit the early turn | The late phase survives. The questioner can know the product before the author records it. |
| [Fresh sign](rotor/CHALLENGE.md) | Send one new sign after confirmation | The next answer reveals it on every matched axis. The return deadline limits the timing accounts with no waiting. |
| [Early request](rotor/REQUEST.md) | Use the orientation of a return question to carry the sign | Both collectors recover it from the usual pages. The extra pulse disappears. The books alone cannot determine when the question was chosen. |
| [Three observers](rotor/RELAY.md) | Give home 11 a choice between confirmation and return | The sign around four lines predicts the effect at home 0. A detour constrains waiting under the same timing model. |
| [Nearest orientation](rotor/COUNT.md) | Remove prepared tags and sign switches | One extra mark separates a one-step interval followed by two steps from an exact mixture with the same endpoints. |
| [Common turn](rotor/RATE.md) | Compare all 100 homes on ordinary openings | Both components of the last turn agree. Two sign conventions give incompatible modular intervals. |
| [Two witnesses](rotor/RING.md) | Keep the original signs and condition on two local comparisons | Two independent signs are necessary in the stated class and sufficient for the largest common positive reference. Waiting remains unresolved. |
| [Retained input](rotor/RETAIN.md) | Keep the direction used for the second answer | All homes see the same turn with no witness filter. A control remembering the local first answer gives a different response on returns. |
| [Question selection](rotor/FEEDBACK.md) | Preserve the reference after readout with full support | A two-read bound limits the independent fraction of questions. |
| [Early prefix](rotor/PENTAGON.md) | Allow the questioner to use both earlier pages | Five equal tickets preserve the entire page law. The current oblique direction still loses the signal. |
| [Finite sequences](rotor/WORDS.md) | Allow adaptive sign thresholds and growing memory | An exact construction for any finite sequence. The measured contacts used at most two turns. |

## Reproduce the results

Use the [pinned Collider kernel](RESULTS.md#replay) and the commands on each experiment page. The kernel changes run in a temporary directory. The OPH repository holds the tests, programs and counts. No public Collider checkout is modified.
