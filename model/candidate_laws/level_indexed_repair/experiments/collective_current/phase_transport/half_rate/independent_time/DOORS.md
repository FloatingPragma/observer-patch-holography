# Three waits determine the position of a clock mark

**2a and 2b · OW-03 and OW-27 · Retrospective.** Observer 65180 can still time a four-mark signal when the response depends on exactly which neighbours paid. The gaps alternate $R,L,R,L,\ldots$ well past the end of the signal. Each four-mark period therefore takes $2(R+L)$. Whether the second mark falls halfway through a pair reduces to **one comparison of three waits** at 65183. Several circuit travel times now admit unequal totals by direction.

[Passive experiment](PASSIVE.md) · [Matched journals](passive.json.gz) · [Job counts](flight/JOBS.md) · [Exact checks](doors.py)

## What the clocks compare

Keep the fifteen observers, first 80 intakes and five ordinary openings 1, 12, 54, 71, 84 of the [job-count test](flight/JOBS.md). Use both bounded Level 202 mountings (collars 28 and 32, opposite scans) and the complete Level 5 sphere. Match payments by endpoints, ordinal and payload. Reversing priority reverses each intake and preserves the issues. This gives 13,219 matched payments on the patches and 5,899 on the sphere, counting priority pairs once. No launch intervention occurs.

Assume a common arrival date within each intake. A station $u$ waits $h_u(I)$ after receiving from the unordered set $I$ of incoming neighbours, then issues one burst. Include outside payers in $I$. Each direction has a fixed flight time $f_{uv}$. All durations are positive. Fit each opening and placement separately.

Use the [midpoint names](MIDPOINT.md). At U count receipts alternately from P and S. Starting at intake one, match consecutive two-link returns USU then UPU in turn until that route test first fails or leaves the panel. Call the first gap $R$ and the next $L$. Every gap equals the one two positions earlier. The table shows the length checked in each of the five openings and two possible pairs of durations in arbitrary units.

| Panel | Gaps | Equal fit | Unequal fit |
|---|---:|---:|---:|
| First patch | 58 | 4096, 4096 | 4160, 4096 |
| Second patch | 60 | 4096, 4096 | 4160, 4032 |
| Level 5 | 26 | 4096, 4096 | 4160, 4096 |

The four-mark signal lasts 23 or 25 marks on the patches and 13 or 15 on the sphere. A change of spacing cannot explain the loss of that pattern within this timing model. Write $h(D,U)$ for the wait at C after receiving from exactly D and U, and similarly for the other pairs. All fifteen settings force

$$
R-L=2h(D,U)-h(X,U)-h(D,X).
$$

On Level 202, U is 65180, C is 65183, D is 65178 and X is 65176. On Level 5 they are 2034, 2039, 2032 and 2036 respectively. Measuring whether the first of those waits is the arithmetic mean of the other two would decide the midpoint question. The absolute rate and its relation to rest energy remain open.

## Do the flight totals agree by direction?

Compare the sum of the six flight durations in one direction with that in the other. Each list returns to its starting station. Use the corresponding Level 5 names in the [reader](flight/jobs.py).

1. 65163, 65178, 65173, 65266, 65277, 65252.
2. 65169, 65174, 65173, 65266, 65271, 65264.
3. 65171, 65174, 65173, 65178, 65183, 65180.

The table lists circuits where **equality is forced**. For each omitted circuit the reader constructs positive times giving a nonzero difference while preserving the measured comparisons. Equal travel times also fit.

| Wait depends on | First patch | Second patch | Level 5 |
|---|---|---|---|
| Job count, [earlier result](flight/JOBS.md) | 1, 2, 3 | 1, 2, 3 | 1, 2, 3 |
| Unordered set of payers | 3 | None | 3 |
| First payer only, ordinary priority | 1, 3 | 1, 3 | 1, 3 |
| First payer only, reversed priority | 3 | 3 | 1, 2, 3 |

**A control.** Start with all waits and flights equal to 1024. Increase the 65271 to 65266 flight by one and decrease the wait at 65266 on a lone payment from 65271 by one. The same change works at 1583 and 1576 on Level 5. The flight totals on circuit 2 now differ by one. All the ordered books in the test still agree.

For the last two rows the first payer in one ordering is the last in the other. These are separate fits, each assuming coincident arrivals independently. A response sensitive to priority can change subsequent dates, so reversal alone cannot then establish the coincidence premise. Both first-payer fits force the midpoint on the first eleven gaps.

## Verification

Run `python3 -IBS doors.py` here. Each matched receipt gives a difference of intake dates equal to $h_u(I)+f_{uv}$. Sum along a spanning tree within each connected component. Each extra edge gives a signed sum around a closed walk, which must vanish. The reader eliminates coefficients using integer arithmetic. A zero remainder for a proposed equality proves it on the measured system.

For each ambiguity the reader constructs a change in the free variables, solves again for dates and checks every matched edge. It chooses origins for the different components so successive local intakes are at least 1536 apart in the example units. This leaves room for all handling and for intervening intakes without a matched link. These checks cover only the stated panel. They measure no individual travel duration.
