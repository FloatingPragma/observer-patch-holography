# Two identical notebooks, opposite answers about time

**2a and 2b · Level 202, two bounded placements.** X counts from
receipt 11 to 35. Y counts from receipt 24 to 79. Whose interval
lasts longer? The answer reverses when another station changes when
it receives its funding. Each leaf keeps **exactly the same list of
operations through settlement**. Their neighbours record enough
information to tell the difference.

| Funding for F | Order agreed through payments | Longer interval |
|---|---|---|
| Split | Y24 → X11 … X35 → Y79 | Y |
| Late | X11 → Y24 … Y79 → X35 | X |
| Early control | Y24 → X11 → Y79 → X35 | Either |

Each arrow is a path of actual issues, receipts and forward steps
in local books. The middle dots join two receipts on one book.
The split and late comparisons work for **every** strictly increasing
assignment of dates respecting payments, with arbitrary origins.
In the control the intervals overlap without containment. Either
duration ordering can extend to the remaining records, since the
four events are already ordered and their three gaps are free.

## What changed?

Use the [two-frequency preparation](../TWO_RETURNS.md). P, H and D
start with 321 units, S, X, F and Y with one each. All other stocks
and all hands start at zero. P counts receipts from H. At the end
of the specified intake give F the following grants, 40 units in all.

* Split the funding into 20 after contact 2 and 20 after 102.
* Give all 40 after contact 35 for the late release.
* Give all 40 after contact 2 for the early control.

The comparison sought a reversal between split and late, with the
early release as a control. We selected the four endpoints after
searching the records. P has already heard about all four by
contact 100 in every run. The grant at 102 lets the split run finish
on the same total funding. There are 20,460 payments between readers
per run at the first placement, 19,486 at the second.

## The readings at S and F

The path between the leaves goes through S, P and F. When S pays
X for the eleventh time, read the latest Y receipt number that S
has heard about before issuing that payment. A mark of 27 establishes
Y24 before X11. A smaller mark alone cannot establish the reverse.
For that, ask F which X receipt it knew about when it paid Y24.

| P | Funding | S before X11 | F before Y24 | S before X35 | F before Y79 |
|---|---|---:|---:|---:|---:|
| 662994 | Split | 27 | 8 | 75 | 35 |
| 662994 | Late | 18 | 11 | 81 | 32 |
| 662994 | Early | 27 | 8 | 81 | 29 |
| 1728332 | Split | 25 | 8 | 73 | 35 |
| 1728332 | Late | 19 | 11 | 79 | 32 |
| 1728332 | Early | 25 | 8 | 82 | 29 |

At each placement all three releases give X the same 284 codes and
Y the same 586 codes. A code records an issue or receipt and its
door. Even a separate duration function for each leaf with its entire
code list as input must assign the same two durations across these
releases. That contradicts strict containment in opposite directions.
The argument allows different origins per release. A conversion which
changes relative rates using other records remains possible. The
peer marks themselves are such additional information.

## How much must change?

Let C be the duration at X minus the duration at Y in a common
unit. Then C is positive in late and negative in split. If every
payment takes at least d in that unit,

    C(late) − C(split) > 16d.

The difference is the sum of the four cross paths in the two
containments. Each needs at least four payments and intervening
positive local gaps. Waiting can only increase this bound.

There is also a conditional energy test without a travel floor.
Suppose every reader on these paths admits the [closed sharp
predictor](../../../../three_axes/contacts/SPEED.md) of its operation
code with mean energy above ground at most E on the same scale.
Each path starts at a receipt. Before each payment there is a
receipt followed by an issue at that reader, hence two distinct
certain answers. The two-answer bound gives at least h/(4E)
between them. The four paths together then require a change in C
greater than 4h/E including positive travel. The apparatus has yet
to establish this predictor or an independent E. Neither bound
identifies physical seconds or a gravitational delay.

## Replay

Run `python3 -IBS read.py` here. The [checker](read.py) verifies the
[archive](books.json.gz), settles the six releases independently,
matches every transfer by direction and ordinal and verifies every
registered mark against the paths. For fresh native settlements run
`python3 -IB acquire.py` with NumPy and a C compiler. The [acquisition](acquire.py)
uses separate registrations X with F and Y with S and repeats each
with reverse sender enumeration. The payment lists must agree in
all four copies. Service limits locate the checked P intakes only.

## A third observer checks both rhythms

H counts payments from P. Before registering H, we used the payment
paths to predict when H would first hear about each new leaf receipt.
We then reran the releases with X and H registered together and
again with Y and H. The [new marks](home.json.gz) agree throughout
each settlement. Through contact 104 there were **256 new reports**
as predicted. These are new registrations on known payment histories.
The funding schedules and contact patterns had already been read.

Here the endpoints are leaf receipts that H hears about individually.
We changed the Y endpoints from the first comparison for that reason.
The numbers count H's direct contacts between the first reports of
the two endpoints.

| Reported interval | Split | Late | Early |
|---|---:|---:|---:|
| X11 to X35, both placements | 64 | 64 | 64 |
| Y24 to Y81, P at 662994 | 74 | 58 | 64 |
| Y25 to Y79, P at 1728332 | 70 | 55 | 60 |

H can see the reversal on this comparison too. Identifying a
difference in reporting dates with the duration at the leaf would
require equal reporting delays.

## Two clocks at the same energy

We tested three clock proposals from the smaller releases on these
six preparations. Use the [same phase convention](../TWO_RETURNS.md)
on P and H through turn 104. Use slots of length T/N. The phase
entries below are slot numbers. The first is assigned to issue 0.

| Slots N | Phases | Direct flight d/T | Mean predictor energy in h/T |
|---:|---|---:|---:|
| 8 | 0, 1, 2, 4, 5, 6 | 1/16 | 7/2 |
| 9 | 0, 1, 2, 5, 6, 7 | 1/9 | 4 |
| 9 | 0, 2, 3, 5, 6, 7 | 1/18 | 4 |

For each reported leaf receipt that H first learns about at
contact k, try the date (k−3)T+s, where s is the time assigned
to receipt code 4 within a period. This fixes the reporting delay
within a placement. On each grid all **1,248 direct payments**
take exactly d. Every other payment can take at least d with
positive local gaps. The [check](home.py) constructs dates for
all operations and verifies every matched transfer. The test
constrains the recorded payment paths. It supplies the grant
schedule separately and places no travel time on the interventions.

The energy column belongs to a proposed closed predictor queried
at the assigned dates. Prepare equal amplitudes on N energies
j h/T for j from zero to N−1. After a nonzero whole number of slots
short of N, the overlap with the starting state vanishes by the
sum of the N roots of unity with that phase increment. Hence the
N slot states are mutually orthogonal. Read them in that basis,
labelling the six selected positions by their codes. The mean
energy above ground is (N−1)h/(2T). This supplies a clock and
queries it at actual operations. It neither schedules those queries
nor measures a leaf's energy.

The two nine-slot clocks have the **same Hamiltonian and mean
energy** and predict different flights. At H compare the gap from
issue 0 to 1 with that from 1 to 2. An independent timing reference
would see a ratio of one on the first nine-slot clock and two on
the second. The present marks do not choose between those values.

Run `python3 -IBS home.py` for the reporting and grid checks.
The native acquisition command above also replays both H registrations.
