# Can observer 8 distinguish interior paths from surface paths?

**A three-direction echo would distinguish two simple alternatives.
The sampled appointments cannot carry this echo.** The test below
is a design calculation and a separate check on real records.

[Calculation](echo.py) · [Every window](echo.json) ·
[Independent path count](test_echo.py) · [Data](held.json.gz)

## 2a · Proposed measurements on one origin clock

At loop 12 on home 8's face, imagine immediate repeaters and
a fast pulse sent on a tick. Count the first tick by which the
last return is available. The [static curved chart](SINGLE.md)
gives $2N D(\theta)/6$ periods for $N$ round trips. These
predictions keep their bins under the stated 0.2% changes in scale.

| Mirror | Angle | Trips | Predicted duration | First tick |
| ---: | ---: | ---: | ---: | ---: |
| 33 | 72° | 7 | 2.91522 | 3 |
| 2 | 148.28253° | 6 | 5.10769 | 6 |
| 21 | 180° | 1 | 0.98050 | 1 |

Write $x_i$ for time per round trip to each mirror. Those bins
would imply $x_1\le3/7$, $x_2>5/6$ and $x_3\le1$.

* Surface arcs at any constant speed with a common fixed delay give
  $x=\alpha\theta+\delta$. Linear interpolation of the two outside
  upper bounds gives $x_2\le0.832183<5/6$.
* Straight chords of a stationary Euclidean sphere give
  $x=\alpha\sin(\theta/2)+\delta$. For nonnegative common delay,
  $x_2\le(3/7)\sin(\theta_2/2)/\sin(\theta_1/2)<0.702$.

These are narrow hypotheses. In particular a different delay at
each mirror or different repetition speeds defeat the comparison.
The surface rejection has only 0.00115 periods of margin per trip.
No such echoes have been recorded.

## 2b · Check every available appointment window

Use the actual visits on ordinary settled openings 202612919–924.
Offer more access than an actual tag would have. Start at any
home holding 12, accept any home holding the chosen remote vertex,
and allow waiting, copying or crossing at every scheduled encounter
regardless of the actual transfer. Require successive visits to the
remote and local groups. The groups are disjoint for each test.

At every encounter pool the largest number of alternating station
hits available to either party. Each party can extend it by one
if it now occupies the next station. Retaining the highest count
suffices because one visit adds at most one. The independent test
keeps all possible counts. Use one ordered appointment pass per
origin period and carry each home's result to the next pass.

| Mirror | Complete windows | Most round trips possible | Required |
| ---: | ---: | ---: | ---: |
| 33 | 63 of length 3 | 2 | 7 |
| 2 | 46 of length 6 | 1 | 6 |
| 21 | 75 of length 1 | 0 | 1 |

Thus a message restricted to these actual visits could not have
done the experiment. Independent loop propagation, changed orders
and additional channels are outside the count. It would be a
mistake to report a measured failure of the curved light times.
The proposed detector has no qualifying trial.
