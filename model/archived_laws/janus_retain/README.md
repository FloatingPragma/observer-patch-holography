# Janus Retain

**Archived on 29 December 2026.** [Level-indexed repair](../../candidate_laws/level_indexed_repair/README.md) is the OPH reference repair law. The results below belong to this experiment on Janus and its stored spheres. See [the archive](../README.md#janus-and-its-experiments).

Can a home undo an incomplete answer before it knows the next question? **It can announce a successful recovery in at most $1-1/\sqrt5$ of trials** under the [six-detector conditions](DERIVATION.md). One extra comparison attains this bound. A second derivation starts with [opposing answers and a change of orientation](SYMMETRY.md). It fixes the response without prescribing a quantum update or an accuracy objective.

This is an experimental memory rule for the [Janus Balance](../janus_balance/README.md) switch. The reference candidate is [Janus](../janus/README.md). Its three sharp replies are unchanged. The final law remains open.

[Plan](PLAN.md) · [Scorecard](SCORECARD.md) · [Reversible phase](LOOPS.md) · [Exact calculation](certificate.py) · [Replay](#replay)

## 1 · What the home retains

Start with the [local contacts, service and delivery](../janus_balance/law.py). For a new reply the home sends two signs on a port. The service peer compares them and returns their product. A sharp reply replaces the active input with the signed port. A weak reply leaves a different table of six contrasts for the next question. The [law](law.py) computes it from the previous sharp answer and subsequent local records. The next comparison uses this table to turn the detector privately. It sends the same public request code for every registered setting. At zero strength the response stays unchanged. All previous pages stay in the journal.

Only earlier local records affect a new reply. Every home also receives the opening reports its neighbours first learned at the preceding count. Thus the [same coverage proof](../janus_balance/README.md#1--what-changes-at-the-home) holds. On 20 and 80 homes there are six and twelve replies per home respectively, then one final delivery. Every eligible order settles with the same books at fixed tickets. The [tests](test_retain.py) compare three orders on both screens. These counts give no physical clock rate.

## 2a · What selects the update

* The [score calculation](DERIVATION.md) asks how accurately the home can answer a later, independently chosen question after one partial reply. It uses only the native poles and a five-port ring. The optimal mean aligned accuracy is 96.48 percent. The signed reset on that same weak reply gives 57.45 percent.
* The [reversal calculation](SYMMETRY.md) replaces the score and the bound on squared contrasts with explicit tests. Keep the two pole preparations, balance a ring against the axis and undo opposite answers. These leave a free turn. Registering the two adjacent ports fixes it. A fifth turn passes the reversal test and fails the withheld comparison.
* Repeating the weak question gives a reversal on two fifths of all trials. A second detector optimized to announce recovery succeeds more often. It loses more information when it fails. The better choice depends on what the observer wants to predict.

Six native weak comparisons also give a [conditional rotation](LOOPS.md). Reversing the order changes the sign product on return. Only 664 of 40,960 trials return, and the proof limits how often longer sequences can do so.

**Scope of the correction.** On announced success the later probability table returns exactly. An individual random sign need never repeat. The device retains information beyond the early weak reply, which distinguishes this experiment from [transfer by a message](../janus_balance/TRANSFER.md). A classical computation suffices to realize it. The result gives no evidence yet for a protected quantum state shared across homes.

## 2b · What the observers compared

Every home makes an opening sharp comparison from an independent uniform native input. Its signed answer labels the preparation. Home 0 obtains each opening by delivery. At each subsequent comparison, the [reader](trial.py) takes the answer from the service peer's next receipt and verifies it against the author. The late detector reports only its sharp sign and port. The scorer opens the preparation record separately. The complete journals do expose the labels. Reports are matched by author and local service count. No common elapsed time is assumed.

Each arm uses 512 new 20 home screens and 10,240 preparations. After the opening, draw a uniform weak axis. Ask one weak question, repeat it, or follow it with the correction on that axis. Ask an independent uniform sharp question next in every case. The aligned score is the fraction with correct sign when the last axis matches the preparation in either orientation. The oblique contrast multiplies the last sign by the sign of the preparation's projection. In the last two arms opposite answers indicate success. All failures enter the totals.

| Comparison | Prediction | [Records](trial.json) | Mean | Radius |
|---|---:|---:|---:|---:|
| One weak, aligned | 0.9648 | 1,626 / 1,692 | 0.9610 | 0.0403 |
| Repeated, reversal | 0.4000 | 4,034 / 10,240 | 0.3939 | 0.0164 |
| Repeated, restored aligned | 1 | 638 / 638 | 1 | 0.0656 |
| Repeated, restored oblique | 0.4472 | 1,476 / 3,396 | 0.4346 | 0.0569 |
| Repeated, same signs aligned | 0.8889 | 874 / 989 | 0.8837 | 0.0527 |
| Repeated, all aligned | 0.9333 | 1,512 / 1,627 | 0.9293 | 0.0411 |
| Correction, success | 0.5528 | 5,659 / 10,240 | 0.5526 | 0.0161 |
| Correction, restored aligned | 1 | 967 / 967 | 1 | 0.0524 |
| Correction, restored oblique | 0.4472 | 2,172 / 4,692 | 0.4629 | 0.0476 |
| Correction, failed aligned | 0.6667 | 545 / 790 | 0.6899 | 0.0580 |
| Correction, all aligned | 0.8509 | 1,512 / 1,757 | 0.8606 | 0.0389 |

For $m$ comparisons the simultaneous 95 percent Hoeffding radius is $d\sqrt{\log(40m)/(2N)}$ for range width $d$ and count $N$. Use $m=6$ for the first two arms together and $m=5$ for the new correction arm. Oblique contrasts have width two. These bounds condition on the respective counts and assume independent ideal tickets across authors and screens. Authors in this protocol never use incoming answers to choose their comparisons. Copies give no extra samples. The indexed pseudorandom replay checks the implementation under this design.

### A request that leaked the answer

An earlier version used the ordinary sharp request when the last signed tag already matched the retained direction. After one weak reply on axis $q$, that flag occurs with probability $(1+g)/2$ on the balanced mixture of its two poles and zero on a balanced oblique pair, where $g=1/\sqrt5$. Both preparations have zero mean contrast. The flag therefore breaks mixture equivalence. The corrected protocol always sends the registered request through the late comparison. Its private sharp table is identical in the affected cases. Replaying all seeds leaves the sign counts unchanged. The [old book digests](leak.json) and [header reconstruction](trial.py) preserve the failed test.

## Can correction protect every answer?

A [four-slot calculation](PROTECTION.md) gives identical early reports with two different later phase predictions. Keeping the original local updates forces the independent distribution and exposes a joint label. Correcting every branch needs a different memory operation. The proposed joint operation remains a calculation.

## Replay

From the repository root in the model environment run

~~~sh
python -B -m pytest -q -W error --confcutdir=model/archived_laws model/archived_laws/janus_retain
python -B -m model.candidate_laws.janus_retain.certificate
python -B -m model.candidate_laws.janus_retain.trial
python -B -m model.candidate_laws.janus_retain.twist
~~~

[Exact enumeration](certificate.json) covers all 6,912 signed pairs of weak decisions including changed axes. The [audit](audit.py) reconstructs the repeated-axis state directly from the counts of signs and uses the independent interval reader on the same tickets. [Screen receipts](trial.json) and the [orientation receipt](twist.json) include the native atlas SHA-256, first seed, count and SHA-256 of concatenated binary [book digests](../janus_exchange/audit.py) in increasing seed order. The order selector is the seed modulo three. Exact triples $[a,b,d]$ denote $(a+b\sqrt5)/d$. Every experimental book comes from the OPH implementation of Janus Retain.

A1 still needs the complete port current and refinement. A2 still needs the shared action across refinements. A3 still needs the reference and the entropy minimum for the complete repair. The detector requirements are candidate constraints. Physical distance, proper time, gravity, particle identity and rest mass remain open.
