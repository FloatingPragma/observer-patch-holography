# Clock conversions and two neutral products on the level-202 centre

When both stations measure the same three rates, the largest subset compatible with passive balance under one fixed calibration contains **10 of 999** two-sweep windows. Widening each interval to cover either station gives a separate robustness check. A fixed conversion of the two clear clock rates can put at most **11 of 999** two-sweep windows inside the conservative zero-work bands. One rational pair attains eleven in those bands. The comparison lets the marked drop and each clear rise change between one and two lines on every date. The bound concerns availability of a balanced transition on this face. Predicting a decay rate also requires the source to populate that transition. [Protocol](DESIGN.md) · [Dated decisions and calibration witnesses](records.json)

## What the three clocks measure

The level-202 centre has one mark at port 10. Its first incident triangle places the two clear clocks at ports 0 and 7. The formation run supplies every internal comparison word, its sweep order and both stations' terminal optical records. On fresh copies at the same settings, the collective clock experiment reads the three angles of the ordered ten-visit words and the duration of its ten-visit reference. The replay reconstructs each rotation directly from the dated sign bits and compares its trace angle with both independent phase banks. It divides each bank's phase interval by that station's reference-duration interval and rounds outwards to a billionth of a chart unit. The source's simultaneous 99% counting enclosure covers these banks. Overlapping windows need no independence for the deterministic coverage bound. [Source clock protocol and counts](../collective_block_clocks/README.md) · [Native archive and HTTPS range reader](https://floatingpragma.ai/experiments/lss202-data.html)

Write the three positive rates as $p,q,r$. For a given date, the measured bands permit zero work when some $m p=a x q+b y r$, with $m,a,b\in\{1,2\}$. The relative conversions $x,y$ apply to all dates. For the conservative bound each port receives the hull of its two station intervals. Sampling a date uniformly from the 999 gives an upper bound of 11/999 on availability under any fixed conversion in this panel. A decay triggered on a restricted set of dates can have a different conditional probability. A positive work store, other product spectra, or dates with different clock conversions are distinct hypotheses.

## Why the continuum of conversions is covered

Set $u=x/(x+y)$ and $s=1/(x+y)$. For each rung triple, the allowed interval of $s$ has affine lower and upper edges in $u$. Its lower edge joins $b r_{lo}/(m p_{hi})$ at zero to $a q_{lo}/(m p_{hi})$ at one. Its upper edge uses the opposite interval ends. These are necessary and sufficient bounds for the independent box of three rates. Including zero clear weights at the two endpoints enlarges the admissible set. The case $x=y=0$ cannot balance a positive marked drop.

At fixed share, move an admitted scale down to the highest lower edge among its selected strips. Every selected date stays admitted. Following each lower edge and counting the union of its eight closed intersection intervals per date therefore gives the exact maximum for a finite group. Counting touching endpoints before removing intervals includes isolated solutions. Summing the 111 nine-date maxima gives 305 as an independent, loose upper bound. [Rational intersection sweep](coverage.py)

For the full panel, each dyadic share cell projects every strip onto the scale axis. The extrema occur at the cell ends. Outward integer rounding includes the floor of every common scale in the cell. Unioning by date prevents multiple rung choices from increasing coverage. A midpoint witness uses inward rounding and is rechecked in the original two-weight coordinates. The 2,844 terminal cells leave four distinct twelve-date alternatives. An exact rational sweep over each entire alternative gives maxima of eight, seven, eight and eight. Between successive interval starts the active set can only shrink, so no omitted set can do better. The witness $x=61400/106969, y=4136/106969$ attains eleven on the station hulls. It is selected to show sharpness and has no independent time calibration. Seven dates at that witness also allow the same rung triple at both stations separately. [Integer cover and exact refinement](global_bound.py) · [Independent intersection tests](test_transfer.py)

Requiring one underlying rate in the intersection of both station intervals gives a sharp maximum of ten. This second calculation tests a common set of three rates at each date. The rational calibration and every admissible date are in the receipt. Each date is allowed to use any rate within its measured interval. This grants more freedom than a joint model of shared calibration errors. Each compatible date supplies a candidate for a release experiment. An observed decay requires a recorded release.

## Using the local detector as a clock

Each station can instead use its actual zero, one or two terminal clicks at each port as its count of elapsed ticks in that block. Only a positive count permits division. Both stations obtain three working clocks in 544 windows. Every one of the eight line triples is separated from zero work at each station on all 544. On 320 windows one station stalls and on 135 both stall. All their ticks and admissible triples are retained by date. This is a direct test of the two-sweep optical counting convention. A longer-lived material standard and its transfer to a physical product on the signed release require independent records. OW-24 also requires species identification and a lifetime.

## Replay

From the repository root:

~~~sh
python -B -O -m model.candidate_laws.mamenas_visser.openwave.row_24.product_time_transfer
python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_24/product_time_transfer
~~~

The offline replay binds the simulation export and source phase receipt by SHA-256. For a live cross-check, fetch the centre export and use the published HTTPS reader with the centre ID from the run manifest and `--sweep 1 --sweep 179 --sweep 1000`. Supply the two files to the replay with `--archive center.records.json --range-sample sample.json`. It checks the owner, run metadata and complete dated records. The other owners of the 10,003,960-owner run lie outside this analysis. [Centre export](https://dovybzrnzxfo1.cloudfront.net/runs/20261130-c091c67393-visser-10m-1000sweep/center.records.json) · [Run manifest](https://dovybzrnzxfo1.cloudfront.net/runs/20261130-c091c67393-visser-10m-1000sweep/complete.json) · [Range reader](https://floatingpragma.ai/experiments/lss202-query.py)
