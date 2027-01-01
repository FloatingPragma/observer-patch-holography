# Two returns to 46 test a clock at 69

**2a and 2b · Bounded Level 202, seed 1477, q97, cut at25.**
Observer 46 learns the price measured at 12 on a return whose
entire path stays the same when the moving unit is withdrawn.
The price changes by one. The return still takes one local receipt
credit. The records distinguish the news from any change in travel time.

Two ways of assigning durations to the same payments give a further
test at observer 69. At the shortest allowed common return duration,
the two accounts predict **6** and **7/6** for the ratio of two
consecutive intervals at 69. These are conditional predictions.
The observers have yet to measure that ratio independently.

## Where the news comes from

Compare the [504 releases](TRANSFER.md) after the [closed price
measurement](../README.md). Each buyer admits a single unit on
each of three preparations. Replacing the withdrawn surplus restores
the original payment books. Withdrawal alone leaves the **whole
probe path unchanged at 106 of 168 buyers**. The 166 homes touched
by those 106 probes have identical compact payment histories before
launch on both arms.

Reconstruct the latest receipt of every reporter known at each of
those homes at launch. Match each incoming credit to the payer's
preceding credit by contact and ordinal and follow the predecessors
back through the [opening words](past.json.gz). Among these homes
the only differences are the reports from 25 held at 5 and 27.
Both already hold 113 on retention or 114 on withdrawal. All others
have at most 110. Observer 25 itself is at 115 in either case.

| Visits on an unchanged path | Buyers |
|---|---:|
| Neither 5 nor 27 | 78 |
| Only 5 | 10 |
| Only 27 | 17 |
| Both | 1 |

No unchanged probe visits 25. On the first 78 paths even all latest
credit columns agree throughout the new payments, by induction on
the successive transfers. On the other 28 the probe picks up the
distinguishing mark from 5 or 27. On both arms subsequent receivers
keep the higher report. This concerns the readings at launch and
on the probe, without assuming equality of all earlier information.

## A price arrives on the second return

Take the 17 buyers whose probe visits 27 and misses 5. On each
copy 46 receives from 71 at credit 90, pays 31 and gets a return at
91, then pays 27 and gets a return at 92. The second excursion goes
through 44 before returning via 27. Its length varies from 16 to 48
directed transfers across buyers. Both service orders have the same
[local readings](census.json.gz).

| Credit at 46 | Latest from 0 | Latest from 25 |
|---:|---:|---:|
| 90 | 153 | 110 |
| 91 | 153 | 110 |
| 92 | 156 | 113 kept or replaced, 114 withdrawn |

The last mark minus 111 recovers 12's price on **all 51 copies**.
The source comparison changes neither of 46's two elapsed receipt
counts. The second return carries information acquired before this
probe. Treating the jump of three or four in the report as time
spent in flight would misdate the underlying events.

For buyer 178 call the translated durations at 46 of credits
90 to 91 and 91 to 92 respectively $U$ and $D$. Break each trip
into steps from a receipt to the next receipt along the probe,
including handling. For positive step durations with largest to
smallest ratio $F$, necessarily $F D/U\ge 24$. The two trips have
2 and 48 steps. This is sharp on that one pair alone, for instance
by giving every step the same duration. It needs no transfer to
another launch.

## Which timing assumptions can transfer?

Work inside **one** source arm. Buyers 131, 174 and 178 give 46
identical opening records, probe words, both registered counters
and all [five labels](visits.json.gz). Test a calibration assigning
the same duration $D$ to 46's second interval on these launches.
Allow every directed flight its own duration at least $f>0$ and
each turn its own nonnegative wait. A turn is specified by previous
home, current home and next home. Require each of these costs to
transfer across the launches. The first turn is from 31 through
46 to 27. The return ends at receipt at 46.

The 48-flight excursion from buyer 178 inserts a closed 24-flight
trip at 131 into the 24-flight excursion from buyer 131. It removes
one turn from 168 through 131 to 96. That missing turn must cost at
least $24f$ to keep the two totals equal. Waiting that depends only
on the current home cannot do it, since the longer path also turns
at 131. Registering 131 instead of 0 would distinguish the launches
at 46. The [reconstruction](loops.py) gives 23, 23, 25 on the
shorter excursion and 22, 22, 26 on the longer one. This alternative
column alone still leaves more than one possible length.

## A prediction across every fit near either lower bound

Let $A,B,C$ count the occurrences of each directed flight and each
turn on the second excursions from buyers 178, 174 and 131. Their
flight counts are 48, 42 and 24. Read the cost of a vector by
multiplying each entry by the corresponding duration and summing.
Each of these three vectors costs $D$.

On $A$, observer 69 receives at credits 47, 48 and 49, respectively
at positions 3, 39 and 45 measured in transfers from 46 at 91.
Let $I,J$ count the two subpaths between these receipts, including
the initial turn in each, and let $X,Y$ be their costs.

* With directed turns use $T=A$, $P=I$, $Q=J$.
* With equal costs for a turn and its reverse, merge the two
  turn entries. Keep flights directed. Use $T=4A-2B-C$,
  $P=I+A-B$ and $Q=J+2A-B-C$.

In either line $T,P,Q$ cost $D,X,Y$ respectively. The [integer
replay](loops.py) checks that the five vectors $T,P,Q,T-P,T-Q$
have no negative entry. The columns below sum just the flight
entries of these vectors.

| Wait assumption | T | P | Q | T−P | T−Q |
|---|---:|---:|---:|---:|---:|
| Directed | 48 | 36 | 6 | 12 | 42 |
| Same on reversal | 84 | 42 | 36 | 42 | 48 |

Write $d,x,y$ for the first three counts and $e=D/f-d$. Then

$$
 e\ge0,\qquad x\le X/f\le x+e,\qquad y\le Y/f\le y+e .
$$

For $e=0$ the ratios $X/Y$ are 6 and 7/6. Even with $e\le12$
in the respective classes, the directed bound requires $X/Y\ge2$
and the reversal bound requires $X/Y\le3/2$. The two classes use
**different limits on D**. Reversal symmetry alone cannot be
tested by assuming the same minimum in both. If a calibration
instead assigns 69 equal durations, the necessary $D/f$ rises to
78 and 90, respectively.

All four minima are attained. The replay sets every flight to one
and lists integer waits that reproduce both returns with equal
duration at 46 on all 17 launches. The same constructions work
unchanged on retention, withdrawal and replacement. They are
compatibility witnesses for these intervals. They do not calibrate
the rest of the observers' books. Testing the ratio at 69 physically
requires an independent interval standard there, a conversion that
transfers over these two intervals, and evidence for the flight
floor and the bound on $D/f$. No clock outside the observers is
used. These records do not force a gravitational delay.

Run **python3 -IBS loops.py** here. The replay rechecks the source
meters, both matching directions of the paid contacts, the
pre-existing reports, the labelled words, both inequalities and
the attaining controls.
