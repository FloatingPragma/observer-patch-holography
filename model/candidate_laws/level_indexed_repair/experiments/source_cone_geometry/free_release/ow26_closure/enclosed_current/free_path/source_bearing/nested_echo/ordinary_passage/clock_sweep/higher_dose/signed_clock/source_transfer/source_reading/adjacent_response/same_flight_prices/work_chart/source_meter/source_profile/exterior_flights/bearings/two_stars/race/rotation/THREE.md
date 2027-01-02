# Three readers can compare their clocks without choosing a common origin

**2a and 2b · bounded Level 202, seed 1477.** Use the [same single
releases](README.md) on A or C. Look only at receipts 38–40 of 21,
43–45 of 65 and 95–97 of 3. The ordinary journal of each reader
through its third receipt agrees across launches 8, 38 and 42.

## What can identical books hide?

For an outer reader X, middle reader Y and inner reader Z the nine
receipts occur in the order **X X Y Y Z Z Z Y X**. The roles rotate.

| Launch | Outer | Middle | Inner | Flights in the two intervals at 21 | At 65 | At 3 |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 21 | 65 | 3 | 2, 38 | 8, 22 | 10, 2 |
| 38 | 65 | 3 | 21 | 2, 2 | 8, 30 | 10, 10 |
| 42 | 3 | 21 | 65 | 2, 20 | 8, 2 | 10, 28 |

Register 36 with 21, 92 with 65 or 16 with 3 on separate copies.
Even their reports agree, respectively (20,22,22), (23,26,26)
and (81,82,82). Registering 38, 42 or 10 instead changes at least
one reading at the corresponding reader. These are [actual journal
comparisons](sample.json.gz). The flight counts above serve to check
the paths. The next proof uses only the nine strict comparisons.

Let P and L be the first and second intervals at each reader in a
proposed joint description. Allow separate origins. Suppose the three
P values transfer across copies up to a common factor per copy.
Use that factor to normalize each copy. Strict order then gives

$$
L_X>P_Y+L_Y>P_Y+P_Z+L_Z.
$$

Sum around the three launches. The sum of each reader's outer L
minus its inner L exceeds twice the sum of the three P values.
**At least one reader's L/P increases by more than two** from its
inner to its outer trial. Any prescription assigning L/P from its
unchanged ordinary journal fails under the stated transfer condition.

The [replay](read.py) verifies one sufficient condition. Each directed
transfer may depend on both endpoints' entire ordinary incident
histories, including each one's own grant. Handling may depend on the
local incident history. Use fixed positive flight prices and nonnegative
handling in this class. The three first paths repeat term for term.
After subtracting twice the three P values from the summed difference,
50 flights and 50 waits remain. The bound is sharp. Give every flight
and wait price one and add n to the wait just after each reader's first
new receipt. Each outer-minus-inner difference in L/P tends to two.

**Allowing the relative units to change matters.** If each reader
preserves its own ratio $r=L/P$, then $L_X>(1+1/r_Y)L_Y$ and
$L_Y>(1+1/r_Z)L_Z$. Compare any pair when one encloses the other
by two positions and when their order reverses by one position.
Their relative P values vary by a factor greater than the product
of $1+1/r$ over the three readers. With equal gaps at each reader
this exceeds eight. Equal gaps are possible for the nine readings
alone. Put the three triples at (0,16,32), (17,21,25) and (22,23,24)
in order of role. The readers change relative scales between copies.

## A joint count and a discriminating comparison

After all setup payments clear, record each reporter's own opening
credit. At a reader, count only positive advances of the carried
report above that reference. On a serial release every new receipt
at a reporter before this reading is in its ticket past and any later
one is outside. A donor's initial grant adds no receipt. This permits
an independent reconstruction from the matched tickets. On 69
releases the [18 separate registrations](reporters.json.gz) directly
check 4,098 reports. Joint counts below use the matched copies or
the reconstruction. The apparatus registers one pair at a time.

Over the 7,590 complete trials before the last test, the unique smallest
set of **other** observers whose combined advances strictly order all
nine readings is **0, 8, 36, 38, 42 and 92**. Each is sometimes the
only other observer paid between two neighbouring readings. The six
together cover every gap. The final test also preserves coverage.
No individual foreign reporter can do this. Giving any positive weight
to each of the six preserves order.

For these three launches take the first interval between successive
third receipts divided by the second, then multiply the three ratios.
The unit in each copy cancels.

| Launch | First leg | Second leg | Sole selected reporter in each leg |
|---:|---|---|---|
| 38 | 21 → 8 → 3 | 3 → 10 → 23 → 10 → 25 → 42 → 65 | 8, 42 |
| 8 | 3 → 10 → 23 → 10 → 25 → 42 → 65 | 65 → 40 → 23 → 38 → 21 | 42, 38 |
| 42 | 65 → 40 → 23 → 10 → 23 → 38 → 21 | 21 → 8 → 3 | 38, 8 |

For the six reports the product is **one**. Each reporter's ordinary
incident prefix at the counted credit repeats in its two appearances,
so even a price depending on that prefix cancels. On every one of
230 earlier panels the same cancellation holds for all 15 × 1 × 17
choices of one launcher per mark. There is no requirement that the
nine-event nesting hold on all those choices.

With fixed positive directed flights and nonnegative handling that
adds separate incoming and outgoing contributions, the displayed
product **exceeds one**. The first leg of 42 contains the extra
23 → 10 → 23 excursion relative to the second leg of 8. All other
terms cancel. Unit flights with no handling give 3/2. A wait of two
on the turn 40 → 23 → 38 restores one on these three launches.

## What if every gap must fit?

Use the unweighted six-report count. A [single table](timing.py)
assigns six flight units per advance and fits all eight intervals
on all 11,517 complete trials with unit flights and turn-dependent
waits between zero and eight. No smaller maximum in shortest-flight
units works in that class. Compare 42 with 94, then 92 with 166
followed by 92. At 65 both pairs repeat the second route and
the two vectors of six reporter advances. Thus both first intervals
must agree within each pair even with arbitrary fixed positive weights.
Subtracting the longer first paths from the shorter ones leaves just
the wait on 92→127→92 against eight flights and nine other waits.

The [one-reader bound of ten](README.md#why-no-smaller-ceiling-works)
instead requires 65 to preserve a ratio on all identical books with
8 registered. The six reporters provide more information. This count
is a shared ordering of the specified readings. A physical duration
would have to predict a comparison measured independently of that
choice of reporters and handling.
