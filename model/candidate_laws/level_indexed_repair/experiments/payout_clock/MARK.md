# Can both receivers tell which trip changed?

**2a and 2b · level-indexed repair v0.1 · complete Level 4 sphere.**
A single extra unit at 4410 lets 4452 and 4468 recover the same
distinction from their own receipts. The two receivers share
a report of a detour. The report measures neither the duration of
the detour nor a universal clock. The final law remains open.

[Plan](MARK_PLAN.md) · [Books](mark.json.gz) · [Native runs](acquire_fork.py)
· [Independent replay](mark.py) · [Calibration](NESTED.md)

## Two ways to get the same sum

Use the outer comparison on seed 1477. Give 4468 three units and
every other worker one. Read through the first return to 4468.
The [two trips](NESTED_PLAN.md) on the way round both start and
end at 4452.

| Setting $(i,j,k)$ | X payments | Y payments | Inner reading on a separate copy | Outer reading |
|---|---:|---:|---|---|
| (0,1,1) | 8 | 10 | X earlier | Balance |
| (1,0,1) | 10 | 8 | Y earlier | Balance |

In the outer run **both receivers have the same records across
the two settings**. At 4452 the three payers are 4477, 4363,
4455 and the issues use doors 0, 1, 2. At 4468 two issues are
followed by receipts from 4427 and 4471 in priority order.
The other settings are withheld from the receivers. Neither a
private reader nor one pooling just these books can say which
inner comparison will occur. On an equal mixture the best
success probability is one half. In particular a clock computed
only from those records cannot assign opposite rankings to the
two successive trips on the calibrated scale. An arbitrary
positive change of unit in each trial would preserve the ranking.

**Why moving the five labels alone cannot help.** Keep the
contacts and choose any one legal placement for both runs.
The reference path is identical. The other path lies entirely
on face 8. Only one label can originate there, on an even
register. Along that route the set of even registers visited
up to each of the three receipts at 4452 is the same in both
runs. So is the set before the return to 4468. The only added
side visits are to 4373 or 4405, both odd, from an already
visited register. No pair can form on this arm. Neither named
reader 0 or 7 is reached. The reference arm can bring another
label but the two incoming contacts, masks and priorities at
4468 match, so any page there also matches. This uses the
[opening rule](../../opening.py) and [delivery rule](../../service.c)
and applies only up to the stated cut.

## Change what the receivers can learn

Use placement 2061 with label five at 4410. Add one unit there
in the opening and start doors 4410 and 4405 at 0 and 2,
respectively. The first payment goes from 4410 to 4405. The
reply restores 4405's usual ready door. It retains the label.
The extra unit reaches collection without touching either path
again before the cut.

Only Y at $j=1$ visits 4405. It picks up the mark and returns
it to 4452 on its third receipt, from 4455. The next issue
carries the same bit onwards. At 4468 inspect the receipt from
4471 **only if present in the first intake**. In the two balanced
cases above both receivers therefore see one for (0,1,1) and
zero for (1,0,1). They can recover the inner ranking even though
the outer balance stays fixed.

| Third receipt at 4452 | Same report at 4468 | Opposite report | No such receipt at the cut |
|---|---:|---:|---:|
| Marked | 6 | 0 | 9 |
| Unmarked | 21 | 0 | 9 |

The table includes all 45 settings. The bit identifies $j=1$
at 4452 on all 15 positives and 30 negatives. It cannot give
the ranking everywhere. For example, $(0,0,0)$ and $(1,-1,0)$
both balance at 4468 with no mark, but only the first balances
at 4452. The two receivers' copies of the mark are dependent.

Keeping only the new placement gives neither receiver the bit.
Muting the fifth label on the funded opening removes it and
leaves every signed contact unchanged. All comparison paths
match the original records after accounting for the extra
exchange at 4405. The native service ran both traversals and
both priorities to settlement. A separate payment replay checks
the books through the first outer return. No service date enters
either detector.

Run `python -IBS mark.py`. Repeat with `python -IB acquire_fork.py mark`.
The decompressed SHA-256 is
`273c0ea46c8e9a4b2d59ef6e2f038d36ca213e82d866763eb47d1eef9d88ab01`.
