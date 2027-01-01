# Which clock readings follow from a patch of records?

**Level-Indexed Repair v0.1.** On a bounded Level 202 patch,
observer 1338 can compare two returns with the same brackets
but different counts inside the interval. From four counts a
reader can sometimes recover how often another observer sampled
its clock and predict a fifth return. Two comparisons test whether
direct travel at one speed explains the [three arms](RANGES.md)
and [two diagonals](GEOMETRY.md). Even with drifting clocks, no
stationary Euclidean, spherical or hyperbolic model passes both
under the stated delivery rule.

The unit here is a group of three receipts. Proper time, a
travelling material clock and the final law remain open.

## 2a · What the receivers report

In the [new settlements](acquire.py) with seed 78193, start at
1338's fifth close and consider the seventeenth close at either
306 or 320. A close is every third receipt. Each destination
already knows 1338's close 11. Observer 1338 first has a report
of the destination close at its own close 23. The two numbers
relative to the start are 6 and 18 for both destinations.

Now pool the matched journals of the contributing stations.
Count each station's closes in the interval. For 306 the highest
count is seven at seven stations, followed by six at twelve.
For 320 it is seven at sixteen stations, followed by six at
twelve. The [finite boundary correction](VOLUME.md) gives
6,048 and 7,020 respectively in units of 1/24 of a chart
volume. A single pair of return marks misses that difference.

### Forecast without the monitor columns

Use placement 1 and four initial units unless indicated. Enrol
the first address per sector (a,b), a≥b≥0, with 1≤a+b≤6 from
the contact roster. A sector records a distance and an unordered
pair of steps, leaving rotations and reflections tied. The
15 destinations come from the number of stations on shortest
paths. Use starts 5 and 6 and every span n from a+b+1 through
12. Compute the top two bins of the interval from the original
ticket order before using any monitor reports. Write s for the
largest count minus one and H for the number of stations with
exactly s closes inside.

Predict (s,s+H) at the destination using the [derivation](VOLUME.md).
The native second monitor must be on the opposite lane. On two
separate matched placements, monitor a neighbour one contact
nearer and one farther. For the near neighbour use the same
close index as the destination, for the far neighbour use one
more. Predict (s,s+H−1) and (s,s+H+1). The endpoint itself is
checked by tracing the latest paired credits in both directions.

| Opening | Centre | Attempts | Answered | All three brackets right | Corrected sum predicted by the inferred sector |
| --- | ---: | ---: | ---: | ---: | ---: |
| Complete Level 3 | 2302 | 236 | 236 | 236 | 108 |
| Bounded 202 | 1338 | 236 | 236 | 236 | 236 |
| Complete Level 3, two units | 2302 | 236 | 18 | 0 | 0 |

At two units the other 218 inputs fail the integer test. Of
the 18 answers, 11 agree at the endpoint alone, zero at the
near monitor and two at the far monitor. Shared books make
these comparisons dependent. Each monitored placement keeps
every payment word at its original physical address. Combining
reports from separate replicas is a calculation on the law.
The marks and ticket cuts both follow one causal order.

## 2b · Test the chart before interpreting the count

Start with the [existing books](../two_lines/README.md), seed
78191. For every lane-0 destination within twelve contacts take
starts 5 and 6 and every n from the two-contact distance r
through 12, omitting n=0. Include front events. Compare the
measured integer Y to two predictions.

* **Contact graph.** For each register z use the actual two-hop
  distances from the centre and the destination. Predict a
  multiplicity of max(0,n+1 minus their sum). Apply the triangle
  rule to those counts.
* **Regular chart.** Infer a,b from the number of shortest-path
  participants and use the analytic volume. Exclude from this
  column only missing paths or pairs without an integer sector.
  The last column uses the plain sum of complete intervals without
  the edge correction, on exactly the same comparisons.

| Opening | Exact graph multiplicities | Graph Y | Regular Y | Plain sum against regular Y |
| --- | ---: | ---: | ---: | ---: |
| Level 3 | 2,007/2,250 | 2,030/2,250 | 1,118/2,166 | 262/2,166 |
| Reversed priorities | 1,996/2,250 | 2,020/2,250 | 1,121/2,166 | 262/2,166 |
| Bounded 202 | 2,208/2,208 | 2,208/2,208 | 2,208/2,208 | 264/2,208 |
| Level 3, two units | 12/2,250 | 111/2,250 | 70/2,128 | 70/2,128 |

The regular chart expects 36 stations on ring six. Level 3 has
39. At four units 84 intervals lack the regular sector. At two
units 40 lack a path and a further 82 lack the sector. All 70
regular hits at two units give zero. Keeping the actual contacts
explains much of the discrepancy at four units. Failures of the
graph prediction itself show why a roster alone cannot stand
in for records. The [join test](VOLUME.md#a-check-across-a-join)
gives an explicit failure of the volume interpretation.

## How to repeat the comparisons

From this directory use Python 3.10 or later. The readers use
only the standard library. The last two commands require NumPy
and a C11 compiler. They run the full kernel, verify settlement
and opposite traversal, check payment histories across monitor
placements and compare against the decompressed archives.

```sh
python3 -IBS read.py
python3 -IBS cadence.py
python3 -IBS four.py
python3 -IB acquire.py
python3 -IB range_runs.py
```

[Four counts and a fifth forecast](CADENCE.md) uses the separate
[seed-1477 preparations](../../interval_clock/PLAN.md).
[The range experiment](RANGES.md) adds seed 78197. The Level 202
runs use the bounded patch with its absorbing edge. The archives
store physical addresses, opening details and settlement
fingerprints. The readers pin the decompressed bytes by SHA-256.
[Tests](../../../test_diamond_clock.py) include a separate path
check, the negative controls and the exact inequalities.

[Moving lists and stationary returns](drift/README.md) test whether
dates and fixed local delays can make the earliest reports reciprocal
under translation. The [inverse calculation](drift/SIGNAL.md) gives
a condition on a signal that would select a quadratic spatial form.
