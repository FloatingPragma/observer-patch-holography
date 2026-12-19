# Can two receivers agree on locations from noisy readings?

**Yes, on this repeated preparation.** Receiver 0 and receiver
319 each use a different set of 64 measurements. The interaction
of two pulses gives a unique matching of all 162 anonymous loop
records. Keeping the grouping reported inside each bank then
matches 480 contacts and 320 homes. The correspondence predicts
agreement in electric readings hidden during the match.

The result uses repeated measurements of one field preparation
at Level 2. A separate attempt at comparing different preparations
works with identical detector draws in each pair and is sensitive
to small numerical differences. Neither test establishes distance
or a stable particle. A [comparison on unrelated preparations](../surface_recovery/README.md)
uses independent detector readings to recover the connections
and test which alignments survive.

[Independent measurement plan](AGREEMENT_PLAN.md) ·
[Matcher](agreement.py) · [Results and replay digests](agreement.json)
· [Tests](test_agreement.py)

## 1 · What is shared?

Use the standalone [pulse preparations](FRONT.md) on Unison
Spindle, with separate Loom replays as controls. The final law
remains open. Each run settles completely. Check both receivers'
copies and count the common field once. Use contacts, groups
and readings rebuilt from the deliveries. Both receivers can
perform each calculation. Assign different experiments to them
so that matching two copies of one message cannot answer the
question.

### A clock comparison with common detector draws

On L2-4286093 the first ten pulses give 455 different vectors
of first response labels at 480 contacts. There are 432 single
answers, 21 pairs and two triples. Among 123 contacts with
another eligible pulse, the first available launch at each
defines the allowed additions. None of the single or two-contact
additions distinguishes all 27 tied pairs by the corner rule.
The three selected contacts 86, 8 and 82 split 18, 6 and 3
respectively. This minimality statement holds only for
augmenting those ten with that list and that rule.

Use thirteen other initial preparations, one per source.
Repeat only the changed member of each pair. The unmodified
files come from the [relay panel](RELAY.md). The same receiver
channel is grouped across preparations. Compare the thirteen
delays through twelve labels after launch against the calibration
vectors. Keep an absence as a separate outcome. Hide the order
of the 480 channels. The reader sees just the delays.

| Minimum absolute change, strictly exceeded | Right | Wrong | No match |
|---|---:|---:|---:|
| 0 | 480 | 0 | 0 |
| \(10^{-12}\) | 455 | 0 | 25 |
| \(10^{-9}\) | 69 | 1 | 410 |
| \(10^{-6}\) | 2 | 0 | 478 |

Rotating the source labels by one leaves all 480 unmatched at
zero threshold. This result is sensitive to small differences
in paired computations. We use a different reading to test
what survives independent noise.

[Booking](LOCATE_PLAN.md) · [Pulses](locate.json) ·
[Reader](locate.py) · [Results](located.json)

## 2a · What does one electric contact reveal?

Take the four settings of sources 68 and 99 in [the interaction
test](FRONT.md). Subtract both separate responses from their
joint response and add the response to neither. A background
and any separate terms cancel. Use only this difference over
the electric closing readings of a single contact. Match the
mean from 16 repetitions per setting with fresh meter errors
against all 480 calibration profiles, allowing either sign.
Keep the lower squared error. The calibration uses shared
draws that cancel across settings.

The first six reports leave all 480 tied. At 46 reports the
best answer is correct on 19. At 91 it is correct on **461**.
Rotating the settings gives 3 correct. Differencing the two
halves within each setting gives 2. At 91 reports retain
every contact whose better sign is within a likelihood factor
of 46,080,000 of the winner. The true answer survives for every
contact. The median set has 19 members and only **34** sets
have one. The [coverage calculation](LOCATE_PLAN.md) uses the
specified Gaussian calibration and known means. This follow-up
reuses the midpoint experiment. The [reader](identify.py)
checks all detector draws separately from identification.

[Scores](identified.json) · [Tests](test_front.py)

## 2b · Can two independent sets of readings identify the same place?

Use the same preparation four ways again. Give receiver 0
the 64 repetitions above and 319 a new set of 64. Use both
inboxes to verify each delivery. Keep the four loop channels
and report order. Each bank contains one anonymous record per
corner. A copy at another home contributes no further evidence.
Compute the double difference separately within each bank.
Unlike the first timing test, this comparison has no paired
error cancellation. Both inputs to the matcher are noisy.

A true match has a difference with variance \(2(12/16)=1.5\)
per component. Use the independent Gaussian calibration. After
T reports keep each pair whose squared difference divided by
1.5 is below the upper \(0.01/162\) tail of chi-square on
\(4T\) components. For the planned 91-report comparison, the
probability of losing any true pair is at most 1% in repetitions
of this fixed protocol with fresh draws for both banks.
The first bank also informed earlier tests and power planning.
This is a calibration statement, with only the second bank new.

Require one complete correspondence. Given any perfect matching,
draw an arrow from i to j when i can take j's assigned record.
A different complete assignment permutes records along directed
cycles. Conversely any such cycle permits an exchange. Keep
exactly the arrows whose endpoints are mutually reachable.
The [tests](test_agreement.py) compare this method to exhaustive
enumeration on every three by three input.

| Reports | Correct nearest | Pairs allowed separately | In some complete assignment | Forced matches |
|---|---:|---:|---:|---:|
| 6 | 0 | 26,244 | 26,244 | 0 |
| 46 | 28 | 24,762 | 24,762 | 0 |
| 91 | 162 | 167 | 162 | 162 |
| 91 with settings rotated | 1 | 3 | 0 | 0 |

All 162 forced matches agree with the withheld identities.
At 91 reports the five additional pairs allowed in isolation
occur in no complete assignment. As a separate check, working
in the original order on the Loom copies, the five extra
arrows are 4 to 87, 9 to 54, 109 to 4, 113 to 4 and 151 to
109. They have no cycle.

### What follows for electric measurements?

Now supply the two corner reports incident on each anonymous
contact, and the three contacts in each home's report. Transport
these unordered sets through the corner match. All 480 contact
identities and all 320 home identities agree with the withheld
correspondence. This uses the grouping from each bank. The
groups themselves were never predicted.

Compare the two electric responses on matched contacts in
the same lower-end sign convention. A different detector
supplies these measurements. One degree of freedom per
contact and report gives 43,680. The squared residual divided
by 1.5 is **43,537.06**. This passes the two-sided 0.001 test.
Moving the electric profiles forward one place in the shuffled
list gives 68,307.48 and fails. The calibration applies to
the correct correspondence. A different permutation with
indistinguishable electric responses could pass this last test.

### Limits

Knowing which records correspond would let two experimenters
ask how their clocks compare at the same station. They have
yet to establish that agreement for arbitrary preparations,
independent proper durations, physical range or motion.
The procedure uses four controlled settings, a stable field
history within each setting, and a consistent grouping across
repetitions. Its two pulse choices exploit recorded transfers.
The exchange of inputs and the repeated detector draws are
operations of the simulator experiment. No autonomous observer
has been shown to control them.

## Replay

Use the [pulse archive](FRONT.md#replay) and the original
[relay panel](RELAY.md#replay) with the same clean Collider
checkout. Omit the generation flags when checking saved runs.

~~~sh
p=model.candidate_laws.unison_spindle.contact_echo
python -B -m "$p.locate" temp/locate temp/front temp/relays --generate "$LDC" --workers 4
python -B -m "$p.agreement" temp/second temp/front --generate "$LDC" --workers 4
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/contact_echo/test_agreement.py
~~~

For each digest concatenate the raw SHA-256 values of the
manifest files before hashing, Spindle then Loom. The first
bank includes the original, the ten single pulses in plan
order, both pulses, then streams 0 through 63. The second uses
streams 64 through 127. The timing check uses the original,
the ten single pulses, three further pulses and thirteen
changed starts in the order specified in its plan. The
[relay receipt](relay.json) binds the unmodified starts.
