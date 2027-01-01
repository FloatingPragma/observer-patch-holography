# Two operations let 8 predict which period 19 will record

**2a and 2b · Level 202, bounded apparatus 1486.** Start with the
[ring and two sponsors](../README.md). Register 8 and 19. With both
their books in hand, even after 448 sponsor turns, they cannot tell which
of four preparations was used if they leave the ring alone. A single
paired pulse changes that. Each half alone still hides the pairing.

## What the observers see

Prepare three extra units. One goes to 10. The other two represent two
choices, 21 or 38 and 10 or 3. Compare the first two rows with the last
two, equally weighting the two rows within each pair. This is a designed
comparison. The preparation, subsidies and weights are supplied.

Each operation funds one issue per named recipient. L pays 21, R pays
10, F does both, B pays 38 and 3. Each worker acts at the end of the
group reaching its own 48th receipt. The second operation uses receipt
96. For a hold H, pay 8 and 23 after 64 receipts from their respective
sponsors, 128 for the second hold. There is no shared trigger clock.
These openings extend the earlier panel. F need not advance its
measured phase by one on them.

| Two choices | 8 before | L alone | R alone | F | FF | 19's later period after F alone |
| --- | --- | --- | --- | --- | --- | --- |
| 21 and 10 | 1 | 3 | 1 | 3 | 1 | 4 |
| 38 and 3  | 1 | 1 | 0 | 1 | 1 | 4 |
| 21 and 3  | 1 | 3 | 0 | 2 | 2 | 2 |
| 38 and 10 | 1 | 1 | 1 | 2 | 3 | 2 |

The middle columns give 8's relative pulse position modulo four. Each
side still pays once in four intakes. **8 can predict 19's period by
counting issues alone.** After F, count starts 89 through 104 with at
least four issues in two intakes. Four successes predict a four-turn
period at 19, zero predict two. The starts overlap. The 106th sponsor
receipt at 8 is beyond that test. Its count has reached 19 by turn
108 in every case. Check the prediction on 19's turns 409–428, without
a second operation. This is a retrospective comparison on four settings.

## Check the entire books

Compare a worker's own opening deposit, grants with local positions,
signed contacts and, where registered, the carried partner marks.

* Before the first F payment the four histories at 8 are identical across
  all openings, likewise at 19 (187 and 220 entries). Every other
  worker's complete local history has the same distribution in both pairs.
  Both statements persist for the full run with no operation or one H.
* With only L, the complete pooled record of 8 and 19 depends on the
  first choice. With only R it depends on the second. Either way the
  distributions agree. With F, the individual distributions at the two
  paid workers still agree, while 8 and 19 distinguish the pairing.
* Applying B after F or F after B restores both relative positions and
  both return periods. In a separate service audit all eight signed
  streams from sponsor turns 154–409 agree with the untouched run at
  153–408. Two holds give a two-turn shift. Two F or two B give no
  match at any shift modulo four. The journals retain the operations.
  This inversion concerns the recurring signals.

## What limits the quantum conclusion?

The two choices are ordinary records. Pooling 21 and 10 already reveals
them. Even one extra comparison helps. Register 40 with 19 instead.
The signed contacts stay fixed. At 40 the first four marks from 19 are
0002, 0022, 0022 and 0001 in row order, before F. A final 1 there
identifies the fourth opening. Thus hiding the pairing depends on which
comparisons are available.

One fixed FF trial lets 8 read the successive positions (3,1), (1,1),
(2,2) or (2,3). These distinguish all four openings perfectly. Any
quantum model carrying preparation information solely in one initial
density matrix, with a common subsequent instrument, needs dimension at
least four. Each word's effect acts as identity on one support and zero
on the others, so the supports are orthogonal. Two classical choices and
the paid routing suffice. Neither the original phase alone nor a closed
single qubit accounts for all these observations. An embedded quantum
response remains open.

Run `python3 -IBS check.py` for [the records](books.json.gz), local
comparisons, mark propagation and [independent replay](protocol.py).
Run `python3 -IB acquire.py` to check 88 combinations of preparation,
operation list and receipt priority under both registrations and both
service traversals.
