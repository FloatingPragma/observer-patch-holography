# Which launch did the optical receiver see?

**On each of two prepared Level 202 guides, over 5,000 different
launch sites give the same eleven local payment books and the same
ten payments after capture.** Twelve comparisons of upstream books
suffice to locate the source in the worst case, even if the guide
choice is withheld. These are results on level-indexed repair v0.1.
The final law remains open.

[Plan](STARTS_PLAN.md) · [Earlier six-contact control](../../../photon/charged_target/converted_pair/ORIGIN.md)
· [Recorded flights](../../../photon/charged_target/converted_pair/catch_origin.json.gz)

## 1 and 2a · What the catch cannot distinguish

Prepare the ordinary unmarked optical experiment on the same settled
opening for each source choice on a given guide. The only change is
where the laboratory admits one grant. Consider every station from
1940 through 32676965 in order on the original flight. The last six
payments are

```
32676965 → 32676874 → 32676891 → 32676884 → 32676891 → 32676894 → X
```

X is 32676889. Each experiment settles. One further grant at X buys
a ten-payment challenge ending at 32676879. The reports are ordinary
payment words and their local receipt counts. There are no donor
labels, reader clock marks, grant lists or elapsed times in the test.
Asking for an earlier receipt uses the book of the station that wrote it.

| Circulation | Payments from 1940 | Possible starts tested by proof | Fixed readers needed | Adaptive worst case |
| --- | ---: | ---: | ---: | ---: |
| −1 | 5,169 | 5,164 | 2,582 | 12 |
| +1 | 5,167 | 5,162 | 2,581 | 12 |

**Why the whole family works.** The [book check](starts.py)
pairs the tickets and finds that the stations through 32676965 are
all distinct. None is visited after that station, even in the
challenge. None belongs to the eleven reporters. The repeated
32676891 comes later.

Under the [rule](../../../../../SPEC.md), one extra unit on a settled
opening gives at most one payable task. Each upstream payer had a
resident and had never paid earlier on this flight. At any proposed
start, one local grant therefore buys exactly the issue bought by its
first incoming payment on the long flight. The arriving mask was
empty. The missing earlier receipt changes the source book. It
cannot change the door or any subsequent payment on the untouched
remainder. Induction gives every later bilateral payment, including
the repeat visit and capture. The challenge visits only stations
with identical preparations and subsequent tickets. Thus it too
agrees through clearance. This uses the issued and received entries,
without treating a service step as time.

For comparison, in the [six-corner test](README.md) even the
four-payment launch at 32676891 gives the same initial and final
discharge panels as the long flight. The [check](radius.py)
compares all their assay entries, starting counters and the six
tickets for each direction separately. That agreement ends on a
wider instrument. Station 32676891 itself received twice on the
long flight and once on the short one by capture. On the original
guide the tenth challenge payment also differs.

## 2b · Locating the source from shared records

A comparison requests one complete ordinary book at the agreed
settled cut, including an explicit report if empty. The questions
below concern access to those books. Silence during an unfinished
experiment would be insufficient. No cost or speed for collecting
the reports is inferred.

* **Fixed readers.** Number the possible starts from zero. Neighbouring
  choices differ only at the two ends of their connecting payment.
  The disjoint pairs (0,1), (2,3) and so on each require at least one
  reader. Read the odd positions. The first nonempty book either
  begins with an issue from its own station or names the immediately
  preceding payer on its first receipt. This attains the bound.
* **Adaptive comparisons.** At a middle station, an empty book puts
  the start later. An issue alone identifies the station. A receipt
  and issue put it earlier. With no question at most one candidate
  can be identified. With another question the capacity is at most
  twice the previous capacity plus one. Eleven questions can thus
  separate at most 4,095 starts. Bisection reaches twelve in the
  worst case on both guides.

**Withholding the guide.** This further test was designed after
the fixed-guide check. The two lists start with 1940 and 2035.
One then passes 2044, 2047 and 2042, the other only 2038, before
both reach 2037. From 2037 onward there are 5,159 common sites
including 2037. Hence the union has 5,165 distinct funding sites.

Use the 2,582 odd positions on the longer path. Their first three
are 2035, 2047 and 2037. All later readers occur in the same order
on both guides. The shorter path skips 2047, so its silence alone
can mislead. Search by halving the ordered list, checking 2037
before those two earlier readers when the search reaches that end.
Check 2035 before 2047. A first receipt at 2037 distinguishes
2042 from 2038. The [reader](starts.py) checks every start on both
guides without receiving the circulation or donor as input. Twelve
comparisons still suffice. The longer path already gives both lower
bounds. When funded at or beyond 2037 the two guides give identical
payment words on this test. Identifying the funding station need
not identify the guide.

## 2a and 2b · Does the measured work change?

**Every start in the two lists saves the same one grant on
[W's restored job](../../../energy/rest_pair/optical_x/README.md).**
This is a separate mounting. Its initial optical payments match the
original recordings, through the last issue from A to X. The meter
was silent except where its stations were already on that flight.

The [work check](work.py) matches the full flight digests and
verifies that none of the 22 stations used for the work test is on
the upstream list. This includes every funded station, both ends of
every payment in the trials, W's payee and both restoration outlets.
At capture, shortening the flight changes only the books and turned
doors upstream. The last payment into X fixes the same next service
lane on each flight. A skipped initial visit to a lane with no work
contributes no payment. No station outside the meter has a surplus.
Run the archived bids in order. With the same workers ready, each
successive payment in the record repeats. Induction therefore keeps
all work within those 22 stations. A changed upstream door never
acts. The comparison uses the service rule to predict tickets and
assigns no duration to a visit.

For each start use its own matched controls, with A occupied.
Keep the settled door settings and clear X or fill it locally
before the job. At the winning bids W (32674310) receives from
32674307, then from 32674309, and pays 32674305. The two lower
bids fail. Clearing X raises the winning cost from seven to eight
grants. With restoration the final working holdings, doors and next
lane coincide **within that comparison**. No work is lost. A smaller
budget could not reach those same holdings. Preparations with
different sources can still have different final doors upstream.

Direct local filling reproduces every fresh work word of the
optical trial in this assay. Even the four-payment control at
32676891 has the same price, although on the winning bid the
first payment by 32676874 goes to 32676891 instead of 32676879.
The price is less discriminating than the tickets. The value of
one grant in keV is a calibration supplied at A.

Run `python -IBS work.py` for the implication and
`python -IB work.py --native` to reacquire the six selected
launches per guide and collar. Each of 24 comparisons used three
preparations with three bids each. All 216 new sequences agreed with
the corresponding archived long-flight meter trials, including the
failed bids.

## Reproduction and limits

Run `python -IBS starts.py` for the implication and both searches.
Run `python -IB starts_native.py` in the scientific environment
for the [new native replays](starts_native.py). Widths three and
four, two circulations and eight starts each gave 32 paired
capture and challenge tests. The four interior starts and both
endpoints matched the predicted payment words. Both readers
recovered each of those sites from the later books. Starting one
station farther at 32676874 removed its initial receipt but kept
the ten challenge payments. Starting at 32676891 reproduced the
different thirteen-payment control. These are exact replays on
prepared collars. The count of possible starts follows by proof,
without a separate simulation of each candidate.

The result concerns the origin of one admission. It leaves open
a collective excitation, including one whose scale depends on the
level. To identify a species, a new detector would have to predict
a repeatable property of the released excitation across preparations.
Recovering the source from upstream books supplies no independent
charge, spin, proper time or mass.
