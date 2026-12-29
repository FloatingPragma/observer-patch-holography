# Signed returns

**Can two listeners predict the first signal a third will hear?** On the complete
Level 4 screen, listeners 1011 and 923 read a small excess over two reference
patterns. Together they predict that 919 will first see an excess of
$56/9^8$ at comparison 8. The third book agrees. Three simultaneous pulses
can give all three listeners the same first readings as one pulse. Listener
1005 separates those preparations.

Signed returns v0.1 is an **experimental memory law**. It adds one signed
report or a blank to each payment of [level-indexed repair v0.1](../level_indexed_repair/SPEC.md).
The ordinary payments are unchanged. The signed readings belong to this
experiment alone. The final OPH law remains open.

[Scorecard](SCORECARD.md) · [Local operation](service.py) · [Independent replay](replay.py) · [Field calculation](FIELD.md) · [Clock and signal](READERS.md) · [Checks](test_signed_returns.py) · [Receipts](results.json)

## 1 · What to remember

Three neighbours give a relay three readings. How much should each neighbour
subtract so they agree, with nothing lost in total? If the corrected readings
are equal and the corrections sum to zero, each correction is the reading
less the mean. This fixes the increment. Does the relay remember what it
asked for last time?

* An author in lane zero starts with an integer supplied at opening. It
  reports this same value through all three doors. After one return from
  each door it subtracts their mean from its value and reports again.
* A relay in lane one starts with three zero balances. When it has one
  reading from each neighbour, it **adds** each correction to that
  neighbour's balance and returns each balance through its own door.
  The control replaces the balance by the latest correction.
* Each report waits for the next funded payment on that door. Empty payments
  carry a blank. A reported zero counts. No collector responds. A relay needs
  a fresh report through a door before it can reply there again. An author
  needs the corresponding reply before it can report again. Thus one waiting
  value per direction suffices. No comparison changes funding, hand, mask or
  priority. No pending report can force a payment after settlement.

The mean return is the unique common subtraction minimizing the sum of
squared differences from the three claims. This choice of cost and the
memory update are design inputs. There is no inference of an entropy minimum
from least squares.

## 2a · What the listeners see

A unit at one author and zero elsewhere gives the first three reports
$1,1/3,-13/27$ there. Forgetting the old disagreement gives
$1,1/3,5/27$. The [two face equations](FIELD.md) follow from the reports on
each complete regular patch. The opening, the contact chart and exact
rational arithmetic are supplied. The detector rounds only after delivery.

The table gives one run per setting. The counts agree at stocks four and
two, with either receipt priority. A forecast is one author's next value,
counted once across its receiving neighbours. The last column counts
launches with a forecast for the third listener. Each single launch uses one
opening for the signal and both reference patterns together.

| Screen | Centre register | Listening registers | Signed tickets per opening | Forecasts | Nonzero | Distinguish memory | Phase intervals | Launches |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Whole 2 | 30 | 29, 27, 25 | 10,803 | 1,562 | 344 | 216 | 3 | 0 |
| Whole 3 | 766 | 765, 763, 761 | 36,303 | 5,102 | 189 | 122 | 18 | 4 |
| Whole 4 | 916 | 1011, 923, 919 | 154,956 | 22,013 | 679 | 499 | 84 | 8 |
| Bounded 202 | 1338 | 1229, 1457, 1225 | 80,116 | 10,999 | 505 | 379 | 108 | 8 |

All forecasts agree on the complete comparisons. Over the sixteen settings
37,272 final neighbourhoods lack a required reading. The detector leaves
them unresolved. It also excludes 40 late triples outside the calibrated
chart window. The [collector bound](FIELD.md#where-the-wave-stops) explains
why more payments alone cannot give a longer wave.

## 2b · What they agree on

All 852 tested intervals agree with the phase prediction after rounding
the incoming values to multiples of $1/64$. The same decoder rejects all
852 with memory removed. The [two listeners](READERS.md) locate the
signed launch and forecast the third residual in all 80 enrolled cases at
step $2^{-26}$. These are deterministic checks on repeated carrier books.
The comparison of the listeners' reports is made outside the service.
The law supplies no further delivery of their joint prediction to the third.

Changing the stock can change the number of receipts between identical
phase readings. In a [separate test without the clock pattern](RESPONSE.md)
the readers recover the wave coefficients from the first paid doors and
the responses they produce. With two units, 22 of 24 listener histories
exclude a constant rescaling of the credit gaps for this comparison.
The phases measure completed comparisons. To read proper
time one would need a physical rate and an independent calibration along the
same observer history. The [proper-time theorem](../../../Lean/Time/ProperTimeCalibration.lean)
assumes that calibration. The classical wave leaves the quiet quantum
correlations, the depth reconstruction and the identification of a particle
open.

## Replay

Run from the repository root with the model dependencies and a C compiler.

~~~sh
python -B -m pytest -q -W error model/candidate_laws/signed_returns
python -B -m model.candidate_laws.signed_returns.experiment
python -B -m model.candidate_laws.signed_returns.response
~~~

[The replay](experiment.py) uses placement 1, seed 1477, the default
collectors and the frozen bounded 202 opening of the reference service.
It runs a pulse through each half-service, finishes all payments, reverses
independent work on a fresh opening and checks the ordinary books byte for
byte. The second program matches masks and directed ordinals at both ends.
It finds the first eligible issue after all three credits and uses integer
numerators for each comparison. It reproduces every signed pulse ticket
and both local credit stamps. Because report availability is independent of
its value, the other preparations can reuse these paid books. A separate
[test](test_signed_returns.py) runs the competing launches through the
live service. No scheduler index enters either detector.

Each receipt includes the SHA-256 of the entire ordinary tape and a second
SHA-256 for the ordered signed experiments. The latter covers the setting
of the memory switch and the preparation, then each nonblank ticket in
sender, receiver and directed ordinal order, with the two credit readings
and the exact fraction. Blanks are the complement on the ordinary working
contacts. The bounded 202 result concerns that patch only.
