# Can three observers assign dates from their own records?

**2a and 2b · OW-26 and OW-27 · opening 1486.** Yes on the
[first eleven blocks](modular_source.json.gz), with unrestricted waits
and a change in how 3 prices its entries. A [further pair](rate_transfer.json.gz)
defeats those inputs. One delivered mark already present at 3 suffices
on all fourteen trials including the [middle setting](THREE_REPLIES.md).
These are existence tests on the collected histories. The fitted dates
have no independent timing calibration.

## Which dates must agree?

Use the [registered cuts](MODULAR_PLAN.md) and compare each priority
separately. At 19 and 40 keep the signed peer sequence and incoming
marks. At 3 keep the signed peer sequence alone. Require the same
positive elapsed reading whenever a station's prefix agrees across
trials. Dates must increase strictly along local books and place each
receipt after its matched issue in the stationary comparison. The other
five observers impose all their payment orders but no transfer of dates.

Let $w_{19},w_{40}$ be the respective total receipt counts divided by
104. Use block durations $c_i\sqrt{w_i}$ with fixed positive gains.
The [stationary hypothesis](TRANSFER_PLAN.md) requires

$$
 w_3=(21w_{19}+55w_{40})/24.
$$

This is the mean receipt count on the [original line](CYCLES.md). On
the last two of the eleven blocks, 3 has 494 receipts per lap both
times, but needs $3989/8$ and $496$. Here its signed order can
distinguish the purchases. Use separate closing boundaries after the
postings. Even matching each lap to one equal fraction of its block is
possible if these boundaries are supplied. The dates at the cuts do not
follow from the last postings.

## Constructive check

In the first laps merge equal prefixes at each of the three stations.
Keep every other event separate. Add all local and matched payment
orders. The [check](marked_time.py) finds 16,201 distinct local prefixes
at ordinary priority, 16,200 reversed, with no directed cycle.

Take any topological order, ranks $1\le h\le L$. For a posting at i
assign the following fraction of its block in the comparison, using
$w_i=96$ at the five free stations.

$$
 \phi_i=\frac{4^{h-L-1}}{104\sqrt{w_i}} .
$$

All weights are between 96 and 579, so one rank step more than
compensates any change of denominator. All dates precede $1/104$.
Multiplying by the local block duration cancels the weight. Thus merged
postings have the same elapsed readings. At each named observer every
first lap differs from every other before either ends. The observer can
therefore look up the required boundary and subsequent dates from its
own prefix. For laps 2 through 104 place any ordering of the
[replayed events](modular_source.py) strictly inside the corresponding
lap in causal order. The construction can demand extreme timing
resolution. It allows arbitrary handling and travel times.

## A signal test the dates cannot pass

On the two changed purchases in the first panel, follow postings 2 and
7 at 3 through 8's first subsequent payments to 19. They arrive at
receipts 1 and 2. The issuing interval transfers unchanged. So does the
arrival interval, including both marks of 121. Yet the required rate
ratios of 19 to 3 differ by a factor

$$
 q=\sqrt{\frac{177/(3989/8)}{174/496}}
   =\sqrt{117056/115681}.
$$

Equal total delays for the two signals within each trial are impossible,
even allowing the delay to change between trials. In at least one trial
the arrival gap must differ from the launch gap converted to 19's units
by at least $(q-1)/(q+1)>0.2954\%$ of the converted gap. Indeed the two
converted gaps have ratio q and the arrival gap is the same. Relay
handling alone could make that difference.

On C and D the same two routes and equal early prefixes give
$q=\sqrt{188/183}$. The same bound now exceeds **0.67%**.
This test transfers intervals between **postings**, including issues.
The signed order alone does not give positive physical durations for them.
Each route uses the first subsequent payment to 19 as a relay.
This tests equal total delays on that pairing. It does not identify
the same freely moving body or light signal.

## What the carried count adds

On C, D and the middle setting E, use the 40 count already reaching 3
at [posting 70](THREE_REPLIES.md). On all trials retain this count
if posting 70 is the second consecutive receipt ending at receipt 28.
The two incoming doors make this a completed intake. Otherwise use only
the signed prefix at 3. With that local test, the merged graph on all
fourteen trials is acyclic at both priorities. The numbers of distinct
prefixes are 22,454 and 22,453 respectively. The same construction
assigns consistent dates. The extra information arrives after both
launches and cannot change the equal-delay test.

## Control with an extra message

On the further pair all 104 signed books at 3 agree lap by lap, with
the same grants. Identical closing readings conflict with the required
squared duration ratio $188/183$. Try giving 3 one bit on 8's third
payment to it in lap one. Has 8 already received a payment from 21?
The answers are no and yes, reaching 3 at posting 14 or 15 according
to priority. This bit is computed from 8's book. Its transmission is
an extra assumption, including unchanged service. With that report
allowed on all thirteen blocks, the merged order is again acyclic and
every first lap distinguishable at each named observer.

Run `python3 -IBS marked_time.py` here.
