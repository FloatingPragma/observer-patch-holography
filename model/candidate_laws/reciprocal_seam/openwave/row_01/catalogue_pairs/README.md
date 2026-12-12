# What two loops can tell us about a split charge

[Which records can tell an electric shift from an unread material mark?](TAG.md) · [Origin of the charge assignment](ORIGIN.md)

Two empty stations each receive one product when their neighbours split
a double. Compare the two stations' electric changes. **One such
difference predicts the other 20 differences** once we know which
products arrived. A separate local reading fixes the common offset and
predicts all 40 remaining individual changes.

[Design and source hashes](DESIGN.md) · [Readings](receipt.json) ·
[Calculation](measure.py) · [Tests](test_pairs.py)

## What the observers recorded

Take the [Level 202 pair catalogue](../../../particles/observer_census/free_field/README.md)
at radius 7,904, shot 0. Each endpoint has a signed change at primary
repair. The [extractor](../../../particles/observer_census/free_field/study.py)
checks the opposite copies and retains one orientation. A pair of face
IDs specifies a weighted sum of seam records. We calculate that score.
No instrument is recorded as having read the sum directly. No later
field replay or booked delivery enters the result.

Of 1,189 face pairs, 21 contain strict repairs with weights that cancel
when oriented from the former vacancies. Each has exactly two such
contacts with weights +1 and −1. The 42 contacts involve 84 distinct
owners. Selection uses the published strict flags, geometry and the
[initial load generator](../../../coupled/coupled_run.cpp#L115-L125).
The [seeded draw](../../../coupled/electric_run.cpp#L134-L140) names
each product before its charge lookup. This is a simulation label.
No separate product detector is inferred.

On [faces 2493645 and 2493646](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/2493645-2493646/0),
1433308452 records −3 opposite 1433306392. Station 1433306397 records
zero opposite 1433306399. Their products are 5 and 4. Use this first
unlike assignment to calibrate the difference, in raw units of e/3.
The [reversed assignment](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/6171396-6171398/0)
gives +3. [Two changes of −3](https://ldc.floatingpragma.ai/catalogue.html#pairs/cancelled/9011228-9011229/0)
also show why a zero difference alone cannot establish neutrality.

## What follows

Allow any real responses u and l at a former vacancy for products 4
and 5 respectively. Quiet contacts contribute zero. For product labels
a and b on the positive and negative terms, subtraction gives

    score = (a − b)(l − u).

All four assignments therefore give zero or one signed gap. The first
pair sets l − u = −3. With that calibration fixed, 14 other scores were
zero, three were −3 and three were +3, as predicted. Keeping just the
first pair's positive-weight local reading as well sets l = −3 and
u = 0. Both local predictions agree on all 20 other pairs. This is a
retrospective check on a single archived opening. The catalogue's
other shots check possible assignments separately on each support.

Equal halves of −3, a gap of half the measured size at the same total,
and reversed product responses each miss seven of the 21 scores.
Changing the responses to +3/2 and −3/2 preserves **every difference**.
It changes the parent total from −3 to zero under additivity, all 42
individual readings and all 21 sums. An independent parent reading
would distinguish those totals. These controls change the inferred
responses analytically. The [registered writer](../../../coupled/electric_run.cpp#L100-L105)
restricts the calibration, and the original extractor checks its range.

**OW-01 stays Partial, forecast 🚧.** The difference isolates a charge
gap. Explaining why a single product must carry the whole parent unit
still requires independent selection of the response relative to a
vacancy. These two births do not separate and recombine one parent.

[Which phase identities hold for every split?](SELECTION.md) · [What a quiet neighbour can resolve](../quiet_currents/README.md)

From RER, with Python's standard library, run

```sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/catalogue_pairs
python3 -B "$p/measure.py"
python3 -B -m unittest discover -s "$p"
```
