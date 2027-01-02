# Can the timing account at 65 work for three observers?

**2a and 2b · bounded Level 202, seed 1477.** Yes, with a different
timing table. The [smallest delay allowance for 65 alone](README.md)
is ten shortest flights with observer 8 registered. Require the same
travel and handling table to work for 3 as well and the minimum rises
to **32**. One table at 32 fits 3, 21 and 65 together. Each can use
a different origin and unit. The physical choice of timing table is open.

[Matched records](matched.json.gz) · [Table and forecast](shared.py)
· [Integer proof](joint.py) · [Preparation and controls](README.md)

## The comparison that breaks the earlier fit

Start from A and grant one unit to 12 or 36 on separate copies.
Read the first three new receipts at 3 and 65. Call the first
interval P and the second L at each reader. At 3 even the complete
book with 8 registered agrees through receipt 97, including the
reports 54, 54 and 57. At 65 the reports distinguish the copies.

| Launcher | At 3, flights in P and L | At 65, flights in P and L | Earlier table's L/P at 3 | Joint table's L/P at 3 |
|---|---|---|---:|---:|
| 12 | 10 and 30 | 8 and 4 | 38/10 | 38/10 |
| 36 | 10 and 6 | 8 and 26 | 10/10 | 38/10 |

Suppose identical local records give the same interval ratio.
That alone rules out the earlier table at 3. The table was only
fit to 65. Its success on withheld paths at 65 did not test this
additional requirement.

There is a simpler implication without any price per flight.
On 12 the second gap at 3 contains both gaps at 65. On 36 the
second gap at 65 contains both gaps at 3. Suppose the relative
comparison of the two P intervals transfers across copies, so we
can normalize both P values to repeat. If L/P at 3 transfers too,

$$
L_{65}(36)>P_3+L_3(36)=P_3+L_3(12)>P_3+P_{65}+L_{65}(12).
$$

The ratio L/P at 65 must increase by **more than one**. Even
allowing unequal tick sizes, a prescription giving each reader
unchanged ratios and keeping that relative calibration fails.
The repeated first paths are a sufficient reason for the P
comparison to transfer in the fixed travel and handling model.
Receipt order alone leaves that premise open.

## A sharp bound from three comparisons

Keep one positive duration per directed flight and one nonnegative
wait per ordered turn (incoming neighbour, reader, outgoing neighbour).
Register 8 at each reader on separately matched copies. Within each
row below, the reader's complete registered journal agrees through
the third receipt. One interval follows exactly the same path,
including its incoming contact. Transferring L/P requires equal
durations for the other interval too.

| Reader | Donors compared on A | Identical path | Flight counts on the other path |
|---|---|---|---|
| 65 | 10 versus 12 | P | 8 versus 4 |
| 3 | 12 versus 36 | P | 30 versus 6 |
| 65 | 92 versus 166 followed by 92 | L | 38 versus 34 |

Add the three shorter paths and subtract the three longer ones,
keeping the coefficient of every turn and directed flight. Exactly
one positive term survives, the waiting time on **8 → 21 → 8**.
It pays for 32 directed flights and 33 other waits. The lower bound
is on this particular turn. No calibration of clocks across copies
is required beyond transfer of the three local ratios and the
shared tables.

The [construction](shared.py) sets each flight to one and gives
18 nonzero waits. The largest is 32. At each reader use the first
two payers and the report of 8 at the second receipt, counting
reports below 54 as 54. The table predicts the third payer and
assigns P and L. The two assignments at 65 above are (12,8) and
(12,58). All three readers' intervals are sums from **one** table
on each path, so every shared endpoint uses the same comparison.
This establishes existence on these serial releases. It does not
give a physical second or a unique timing account.

## What was checked independently

The construction used the earlier 11,517 complete releases. It
reconstructs the clipped reports from the earlier credits of 8 in
each chain. On A, clear 98 alone or follow it with one of 7, 98,
129 and 166. Use each of the same 33 launchers. The [new native
replay](matched.py) registers 8 separately with each reader, checks
unchanged ordinary tickets and uses both traversal orders. All
165 trials agree on the order forecast at 65. All **495** local
tests match the third payer and the two sums, covering all 12 table
entries. These trials include the earlier 98-only setup. Five full
routes are new, but the segments between the nine readings all
occurred in training. This is a direct check of the registered
inputs and arithmetic, with limited evidence of generalization.

The [six-reporter count](THREE.md) uses more information. Its lower
ceiling of eight is consistent with this result. An independent
upper bound below 32 shortest flights at the indicated turn of 21
would reject the entire single-reporter class under these assumptions.
Independent comparisons of waiting, flight, energy and gravitational
response remain necessary. No OpenWave standing changes.

Run `python3 -IBS check_follow.py` here. With simulator dependencies
`python3 -IB matched.py` reproduces the native records.
