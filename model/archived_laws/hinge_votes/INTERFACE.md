# Can a receiver predict the last page?

[Hinge Votes](README.md) · [Plan](INTERFACE_PLAN.md) · [Journal](journal.py) · [Hand](native_hand.py) · [Reader](anticipate.py) · [Runs](interface.json) · [Checks](test_interface.py)

**On Levels 0 through 2 all 420 homes predicted their last hand reading and all nine last wave words before the last first reports arrived.** A version earlier, home zero can face identical pages and opposite next signs. The free pulse advances a supplied cell hand. [Two gateways](GATEWAYS.md) generate the installed port response. The same records still admit a [flat table on a patch](PATCH_CLOCK.md). Proper time, a gravitational source and the final law remain open.

## 1 · What is supplied and what runs

This experiment puts the [Hinge Votes repair](README.md) on the [observer interface](../../candidate_laws/FRAME.md#the-observer-interface). It adds delivery of first reports and a hand to that experiment. Other Hinge Votes runs used the contacts without this equipment.

| Part | Implementation and limit |
| --- | --- |
| Ports | Use the [native atlas](../fold/screen.py) and the [Fold instrument](../fold/PROBES.md). Each directed side has its native gateway. Each home has the same twelve generators on thirteen complex coordinates. The instrument checks independence, all 144 brackets, all sixty proper turns and the signed detector bins. Its response is supplied. |
| Pages and repair | Read the opening signs at both ends by two probe columns on the actual gateways. Require opposite readings. Settle the corner votes on the fixed tree. Read both ends again. Only the decoded opening votes and settled signs drive the launch. The tree and the controller's record of writes belong to the preparation. |
| Memory | At version zero each home has its own nine first words. Each new version appends the first reports learned from neighbours, the next nine wave words and the hand reading. Native addresses and the correspondence of slots are supplied. |
| Record algebra and state | A reader can repeat and compare every written entry. The [forecast](anticipate.py) gives a table of certain answers and fair individual signs under independent fair opening sides. It leaves correlations between unresolved answers intact. The seeded runs test the deterministic predictions. |
| Checkpoint | The reader resumes from the local pages, the contact chart and a fixed calibration. A transmitter keeps the two retained entries per corner and the hand between sends. The [tests](test_interface.py) restart the reader with another legal chart signing. |
| Clock | A free turn for each new version after zero, with additional turns from newly received reports. No worker order or remote version enters the dial decoder. |

### Why the copying stops

Each home sends its newest first reports and its three outgoing wave columns once. At the receiver, wait for the corresponding message on all three sides. Process them in local slot order, taking a new origin once and checking every duplicate for agreement. Append a version only when something new arrived. Otherwise send one empty notice and seal.

After version $k$ a home knows exactly the first reports within $k$ contacts. For the induction each shortest route brings an origin from the preceding layer at a neighbour. No shorter route can bring it. Equal routes select the lowest receiving slot. A neighbour's largest contact distance differs from the home's by at most one. Its last productive message therefore suffices for the home's last productive version. Its empty notice suffices to decide exhaustion if it stops earlier. Each version depends only on preceding ones. This proves termination and identical books under fair delivery on this finite connected chart. The reversal of queue order gives a separate check. On Level 2 the last productive version is 21 at 200 homes, 22 at 60 and 23 at 60.

The original wave reflection and routing run with the messages. The extra columns sent at the end do not start a new round of work. Every recorded wave word agrees with the independent [full release](kernel.py) through that receiver's last version. We compare the integers on the grid of $2^{-128}$. The [execution bound](../hinge_ratio/PATCH.md) puts each error below $2^{-80}$ in these runs.

## 2a · What the hand times

Write $D_i$ for the twelve supplied skew generators and $C=\sum_i D_i/12$. The equal pulse has no angular part. With $e$ the last axis and $u$ the unit uniform vector on the other twelve, every $D_i$ sends $e$ to $-\sqrt{12}u$ and $u$ to $\sqrt{12}e$. The two angular rings in each generator have zero row sums. On this plane a signed gateway pulse is exactly a signed free turn.

Choose the reference density proportional to $\exp(-i C)$. It is positive since $-i C$ is Hermitian. The free turn $\exp(T C)$ is its imaginary power at $T$ up to a common phase. The [test](test_interface.py) checks this action on the projector onto $e$. The hold $T=1.6309682414-\phi$ and gain 4096 come from the supplied Fold detector. This uses the displayed area value as a setting. No physical duration or independent determination of that value follows.

Start at $e$. For each new origin take the product of the three incoming signs in its first report. Apply that signed pulse at the receiving gateway. Write $S$ for the sum of those signs, excluding the home itself. After $k$ free turns the two readings along $e,-u$ are the rounded components of

$$
4096(\cos((k+S)\sqrt{12}T),\ \sin((k+S)\sqrt{12}T)).
$$

The [reader](native_hand.py) gets the two integers, $S$ and the chart size $N$. It gets no headers or counts of arrivals. Interval arithmetic distinguishes every signed index from $-2N$ to $2N$ on the tested levels. Both $|S|$ and $k$ are below $N$. The decoder subtracts $S$ and checks the range. The matrix execution agrees with the certified bins at every reading.

| Level | New versions | Zero net turn | Backwards turn | Wrong without the signs |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 100 | 28 | 14 | 92 |
| 1 | 880 | 198 | 218 | 817 |
| 2 | 6,900 | 1,079 | 3,295 | 6,780 |

All 7,880 corrected readings recover the version. Reversing the correction misses the same cases as omitting it. Removing only the free pulse gives zero after correction at every reading. Every wave word and every copied report stays unchanged. On the chosen plane one incoming positive pulse can replace a free turn exactly. An unsigned hand reading cannot separate the two causes. The experiment calibrates a record count within its range. It leaves [local delay and propagation](CONTACT.md) unresolved.

## 2b · What the preceding pages determine

The receiver knows the chart. Fix any legal signing as a reference. The ratio between it and the actual settled signs is the product of a bit at each end of a contact, with values in $\{-1,+1\}$. Indeed the ratios multiply to one around each corner. Those faces generate the cycles of the spherical contact graph. Propagating the bits from the receiver with initial value one is therefore independent of path.

From the reports already present the receiver learns the bits of the next layer too. Each report gives all three magnitudes of each sending neighbour, so it also establishes that neighbour's corner values. This yields a sharp prediction for **one** home $h$ in the next layer.

- If all neighbours of $h$ are in the known or next layers, all nine entries at $h$ follow. Both endpoint bits and all sender magnitudes are known.
- Otherwise flip all sides at one neighbour still farther out in the opening. The flip changes two signs at every affected corner. Opening failures and tree reversals stay fixed. Only sides at that farther home change after repair. All previous first reports at the receiver stay fixed, hence also the wave and hand on those pages by locality. Exactly one of the three incoming signs at $h$ reverses. This involution pairs opposite answers with equal weight under the stated fair ensemble.

The reader can thus tell that the next layer is the last when it is nonempty and every prediction is certain. If there were a farther home, some shortest path to it would supply a counterexample. Predict the next dial by adding one and the inferred signed sum to the preceding dial index. Infer the wave from the reconstructed list of first reports and the locally counted version. The first reports give the launch values, signs and retained pair as in the [patch calculation](PATCH_CLOCK.md). No actual launching array, repair history or future page enters the prediction.

| Level | First reports predicted on earlier layers | Predicted on last layer | Unresolved individual products | Correct final dials | Correct final wave words |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 0 | 20 | 360 | 20 | 180 |
| 1 | 0 | 80 | 6,240 | 80 | 720 |
| 2 | 900 | 440 | 100,740 | 320 | 2,880 |

The plan specified the wave forecast at home zero. We then extended it to all homes. The [audit](interface_trial.py) reuses the calculation only for identical complete inferred inputs at the same local count. In the Level 2 control opening, reversing the three sides at home 312 keeps home zero's entire journal through version 21 and reverses the next products from homes 280, 292 and 315. This control uses a second full settlement. A prediction from available words gives no guarantee that a physical processor finishes before the next message.

## When the hand stands still

**2a · A check without the traffic log.** At home 15 on Level 2 the reader sees the same dial on two successive pages. Each of two projections of a single incoming column tells the pages apart. In the [follow-up](test_stopped_hand.py) the reader infers the net signed turn before consulting the new reports.

Use pilot seed 14130481, the [marked disk](PHASES.md) of radius five with turn and colour zero and the fixed tree. Repeat after reversing the three sides at every home one, three or five contacts from 15. This reverses every sign in the interior while preserving corner votes. Write $a$ for the sum of incoming signs at 15. Test both $a=-1$ and $a=1$. Version zero is the first received group.

On the regular disk the sum of signs alternates with distance. Three signs of sum $b=\pm1$ have product $-b$. The nine homes at distance three therefore contribute $9a$ turns. Change the opening by reversing the three sides at each of homes 30 and 44 when $a=-1$. Include home 0 when $a=1$. These homes lie four contacts away. The switches reverse four of the nine products in the first case and five in the second. In both cases the net contribution becomes $-1$. It cancels the free turn from version two to three. Without that turn the two dials differ.

Both switches and the additional switch reach home 15 away from slot zero on their first arrival. The full wave changes while the three words on that slot agree with the quiet control. Calibrate only on the first two groups of this column. Use the [sum and two difference coefficients](single.py) at known gain. Present the next two groups in reverse order with sixteen fractional bits. Each projection selects versions three and two respectively among 32 candidate positions. That search range tests for aliases in the templates. It confers no extension of the quiet region. The independent replay verifies the bins on the tested groups.

The dial difference is zero and the inferred interval is one version. Their difference predicts minus one signed turn, in agreement with the newly copied reports in both preparations. This identifies a disturbance of a local instrument from another reading on the same release. The comparison needs the prepared quiet lane. Both readers still refer to the same groups. They cannot separate the [time spent processing and travelling](CONTACT.md).

## Replay

The [receipt](interface.json) gives levels, seeds, native atlas digests and the results. The SHA-256 for the pages takes one line per receiver and version in that order. Each line is the Python tuple of receiver, version, arrivals, dial and integer wave with one trailing newline. The wave digest follows the [kernel convention](README.md#replay) through the largest required group. These are fresh Hinge Votes executions in OPH with the stated instruments. They use no Spindle or Collider observations.

~~~sh
python -m model.candidate_laws.hinge_votes.interface_trial
python -m pytest -q model/archived_laws/hinge_votes/test_interface.py model/archived_laws/hinge_votes/test_stopped_hand.py
~~~
