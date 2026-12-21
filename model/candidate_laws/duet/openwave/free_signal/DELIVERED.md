# The first question after a local receipt

The signed readings survive asynchronous delivery. The identities of
the first questions can change. This replay uses the same 24 free
streams as the [archive check](LATE.md) and continues each stream
until each reader has asked both questions or reached its own limit.

[Checker](delivered.py) · [Local cuts and reports](delivered.json)

| Comparison | Result |
|---|---:|
| Readers completing both reports | 96/96 |
| Reports with the same signed contrast as the archive check | 192/192 |
| Different event from the first after the archive seal | 119/192 |
| Face 5 first reports at 1 and 6 naming the same event | 16/24 |
| Face 4 first reports at 11 and 15 naming the same event | 15/24 |

In trial 2, home 15 reads face 4 at its question 117. That very
event delivers the certificate to 11 at its question 109. Home 11
must use the next face 4 report at its question 112. Both see +2.
The event identifiers are [6,112] and [6,113], using the least
numbered participant and that participant's question count.

## What comes through an approval

Use the supplied journal comparison protocol on actual contacts. On
each joint approval the participants share their **previous** receipt
prefixes, retaining the longest contiguous prefix from each of 20
authors. Include quiet and unfunded comparisons if everyone approves.
On a wait each participant keeps its own receipt only. Even on approval
the new receipt of another participant must arrive at a later meeting.
This assumes storage and copying of prefixes at such meetings. It
adds no paid contact, waiting interval or change to the offer rule.

A question requires the previous local events of every participant.
For checking completeness, take the componentwise maximum of those
prerequisite vectors and include all participants' current question
numbers. Induction gives exactly the length of each author's prefix
needed for every receipt in that question's causal past and the question
itself. A vector bounded by the delivered prefixes therefore certifies
all those prerequisites, including every endpoint copy of every wait.
The checker tracks prerequisite vectors separately from actual deliveries.
An incomplete event contributes nothing to the certified history.

## How each reader starts

The declared blank opening has two opposite pairs. Find two strict
events with complete histories and include every face release with
a complete history. Take the union of their histories. Only delivered
receipts are eligible. Two strict events exhaust the load deviations
because no move creates another pair. Reconstruct the signed edges from
changes in this closed union, checking each incoming value. Any two
changes sharing an edge have both endpoint orders in common.

Accept if all face contrasts have magnitude at most two. At this cut
all homes are single and no face can pay. Neither condition can change
in any continuation. Incomparable events omitted from the cut can be
ordered after it, since they share no registers with the events they
pass. Earlier certification cannot follow by discarding a delivered
release. A stable complete subhistory containing both cancellations
would forbid any such extra release.

Start at the first local receipt satisfying this check. Waiting alone
can never complete the history of a missing approval. Count the first
question on each named face **strictly later** at that home, including
a wait. The verifier uses the archive results only for a subsequent
comparison. A cap of 65,536 questions per home was chosen for this replay
of existing streams. Unfinished readers count as misses. The latest
observed question needed was 14,284.

## An earlier matching pair

In 13 trials the same two contrasts had appeared at home 1 while it
still lacked a receipt of a cancellation. In 11 trials both earlier
questions were in the causal past of such a cancellation. In trial 1
home 1 reads 0 and +2 at questions 210 and 226. The subsequent strict
comparison at 6 and 16 includes these questions in its prerequisites.
Home 1 first certifies at question 6970 and again reads 0 and +2 at
6973 and 6974. Matching numbers alone cannot mark completion.
This control compares the readings, not entire identical prior journals.

The receipt stores the delivered prefix lengths in `got` and the
certified subhistory in `cut`. Strict identifiers give the two pairs of
home and question number. The earlier control records face, local
question, local ready count and contrast. Four full native replays
cross-check the accelerated evaluation.
