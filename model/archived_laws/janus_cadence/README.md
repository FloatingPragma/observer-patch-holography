# Janus Cadence

**Archived on 29 December 2026.** [Level-indexed repair](../../candidate_laws/level_indexed_repair/README.md) is the OPH reference repair law. The results below belong to this experiment on Janus and its stored spheres. See [the archive](../README.md#janus-and-its-experiments).

**Can an observer tell a slower response from a longer wait?** On 80 homes three shared calibrations let the sender separate the response of the contact from an undisclosed wait at the other end in all sixteen reserved returns. The peer always received the launch at the first opportunity. Its own comparison sometimes took an extra entry to change. The records locate that difference in the repair.

Two field readings can also slow together on a prepared patch. Trying to extend that prescription to all twelve overlapping patches gives a contradiction for any assignment of different rates that must work for every launch. The [overlap argument](OVERLAP.md) applies even to a nonlinear rule with more memory.

Could a specially chosen launch succeed? With two opposite patches set to different rates on both instruments, we found one launch that fools all twelve period-five tests for six readings. [No launch lasts seven](OVERLAP.md#can-correlated-launches-keep-all-the-clocks-active) with every clock active on any of the sixteen openings in this test.

Janus Cadence is an experimental relative of [Janus](../janus/README.md), the reference law. The final law is open. An entry here is a local count. Proper time, independently measured range, curvature and particle identity remain open.

[Repair](law.py) · [Clock calculation](TIMING.md) · [Overlap test](OVERLAP.md) · [Signal tests](RETURNS.md) · [Scorecard](SCORECARD.md) · [Replay](#replay)

## 1 · Repair

Each home writes three pages per word using the [Janus service](../janus/law.py). Multiply the three first signs to give a local reading. The first word is the opening. The next is the launch. Each contact compares its two opening readings. Equal readings make the comparison immediate. Otherwise store two bits, initially zero.

- An immediate contact acts when the two latest products disagree.
- A stored contact acts when its first bit is one. Move that bit to second place. The former second bit becomes the first, reversed if the latest products disagree.

At both ends take the sign on that gateway two words back, using the launch twice at the start. Reverse it if the contact acts. Use the resulting target in the [cyclic choice of orientations](../janus_carry/law.py). Each provisional first sign occurs twice in the next product. The remaining factors are exactly the three targets. The observer records the actual Janus comparisons and keeps the verdict times the requested direction for the next page. The two bits are sufficient and necessary within the [specified class of contact filters](TIMING.md#1--what-to-remember). The desired repetition is a design constraint.

The [delivery rule](../janus_exchange/law.py) sends whole words to adjacent homes and carries first reports unchanged. On the two supplied charts, immediate neighbours exchange the preceding words. By induction on local entry number each home has the first reports within that many contacts. A shortest unfinished book can advance. Every entry is fixed by its earlier inputs and fresh indexed draws. After full coverage at five or eleven contacts each home takes a final receipt and stops. All ready orders give the same journals. The books contain products from launch at position zero through four or ten. A work schedule has no elapsed duration here.

**What the apparatus supplies.** Each native page uses the twelve ports, the Janus pole weights and a shared chart. Proper turns preserve the dot product signs. The [delivery check](../janus_carry/trial.py) compares every received word and copied origin to the author. The checks concern the two separate charts. A consistent family under refinement remains open. Fixing an opening or launch product reverses the first pole if necessary. A return detector, when present, reverses one pole once after the chosen wait. It responds to the first negative product following the launch. These are preparation and instrument choices.

**What the orientations preserve.** Under independent ideal pole draws, conditional on the axes, the three provisional first signs are independent fair signs. A pole reversal preserves the verdict and the next input. The cyclic operation maps the eight triples two to one onto the four that meet the required product, as in [Echo](../janus_echo/README.md#constrained-entropy). Thus single signs and pairs retain the ordinary distribution. Given the product and two signs, the third is fixed. A controlled opening or launch gives the same uniform conditioning. The optional detector just exchanges the two product classes. When the prefix fixes the target, the allowed class has reference probability one half. Multiplying along the history shows that the rule samples the reference conditioned on the stated product constraints. Among distributions supported there it uniquely minimizes relative entropy to that reference by the conditional relative entropy identity. The reference draw and constraints are supplied. This calculation establishes neither a general quantum measurement rule nor a modular clock.

## Settled readings

### 2a · Can one field reading predict another?

The [plan](PLAN.md) fixes two patches centred at 0 and 58. Each pools ordered replies from thirty authors with launch alignment supplied. The reader sees neither opening nor copies. A first pair of products can repeat every five entries. The second can repeat every four. Their initial bits are independent for fair launches, though they use some of the same words. The [calculation](TIMING.md) chooses two openings A and B of minimum size that double both periods at 0 while leaving them unchanged at 58. C is cheapest for the first pair alone.

At each patch give the [reader](readings.py) the first two pairs of the first instrument and only the initial pair of the second. Use the first instrument to select a repetition count. Predict the next nine pairs of that instrument and ten individual readings of the other. The [results](results.json) give 32 free launches per preparation. Each cell below lists counts at 0 and 58 in that order. Errors count readings within shared trials.

| Opening | Single rate | Doubled | Zero initial pair | Incompatible start | Accepted with second launch bit d = 1 | First pair errors | Other reading errors |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Plain | 23, 26 | 0, 0 | 9, 6 | 0, 0 | 9, 13 | 0, 0 | 0, 0 |
| A | 0, 26 | 25, 0 | 7, 6 | 0, 0 | 13, 11 | 0, 0 | 0, 0 |
| B | 0, 26 | 22, 0 | 10, 6 | 0, 0 | 17, 11 | 0, 0 | 0, 0 |
| C | 0, 25 | 28, 0 | 4, 7 | 0, 0 | 14, 14 | 0, 0 | 92, 0 |
| Free | 8, 0 | 5, 11 | 8, 7 | 11, 14 | 9, 6 | 91, 71 | 69, 54 |

On plain, A and B there are 148 accepted readings of the rate out of 192 patch starts. In 74 of these the second instrument is active too. A fixed unchanged rate misses 150 second-instrument readings on A and B. C preserves the first clock while breaking the comparison. With free openings the proposed clocks have many misses. This failure and the [rarity of the exact conditions](TIMING.md#2b--solve-for-a-local-change) limit the interpretation.

At home 23 one preparation lets the observer recover one of three independent launch bits. The other reveals all three. Yet every [signed turn](TIMING.md#2a--what-reaches-the-signed-turns) is unchanged at matched draws. Reversing poles alone cannot make that angular reading respond.

### 2b · What a signal adds

A and B agree on every passive return to the launching home in the selected product, including any formal continuation of the recurrence. Their other readings differ. A single reply from home 23 to home 20, or the reverse, distinguishes them even with the waiting time hidden, provided enough of the reply is visible. The [signal experiments](RETURNS.md) also test ordinary openings and separately calibrated replies. The recovery is exact within the two specified contact responses and the one-shot detector class. More general relay behaviour can give the same observations.

## Replay

From the repository root with the pinned Python dependencies, use a checkout of the [Collider](https://github.com/muellerberndt/large-defect-collider/tree/90b2466781e78db6ae7ede7be553e1c8151d2940/docs/kernel) in the directory named by the LDC environment variable. The [driver](collider.mjs) checks the three kernel files by content, rebuilds stored actions from earlier products, runs the native services and checks their receipts. Python checks the full outer delivery, preparation, response and settlement. The two implementations compare SHA-256 digests of the authored page streams by batch. The Python receipts also include a digest over complete journal hashes. Separate batches reuse some earlier controls as specified in the plans.

~~~sh
python -B -m model.candidate_laws.janus_cadence.design
python -B -m model.candidate_laws.janus_cadence.overlap
python -B -m model.candidate_laws.janus_cadence.trial
python -B -m model.candidate_laws.janus_cadence.delay
python -B -m model.candidate_laws.janus_cadence.pilot
python -B -m model.candidate_laws.janus_cadence.calibration
python -B -m model.candidate_laws.janus_cadence.restricted
python -B -m model.candidate_laws.janus_cadence.turns
python -B -m pytest -q -W error --confcutdir=model/archived_laws model/archived_laws/janus_cadence
node model/archived_laws/janus_cadence/collider.mjs "$LDC/docs/kernel"
~~~
