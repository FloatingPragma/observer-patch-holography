# U records the two orders and the inverse checks

**2a · Level-indexed repair v0.1 with mounted permissions.** On the
complete Level 5 sphere U is 2034 and C is 2039. In the two bounded
Level 202 replays U is 65180 and C is 65183. U counted its fourth
receipt from each of P and S. On opening 3, C paid alongside **both**
of these receipts after T then J, and alongside **neither** after J
then T. On opening 14 the answers reversed. Both orders cost 44
payments from the seven sites on opening 3 and 40 each on opening 14.

The result checks [a forecast from passive records](ORDERS.md).
It uses the same two answers on the same circuit throughout an
uninterrupted program. The [earlier pulse](../../experiments/collective_current/phase_transport/half_rate/independent_time/TURN_PAIR.md) launched
one phase from opening 3 by permitting two payments at a selected
credit. This test uses four preparations, caps at two stations and
immediate responses to specific receipts. It tests both orders and
inverse commands. The laboratory supplies those permissions.

The four openings supply both the forecast and the enrollment. The
check on fresh copies concerns interventions on those openings.
[How much has to be remembered?](MEMORY.md) Even after all seven
spending reports agree, U can need a receipt recorded elsewhere.

[A clock mark at C](MARKS.md) predicts U's later answers on fresh copies.
[A third command](MIX.md) generates all 24 permutations on these four
reports. [Three questions](LATE.md) share the same prefix and have
different classical and quantum predictions under a memory limit.

## What U read

Take the [third six-stripe preparation](../../experiments/collective_current/phase_transport/half_rate/independent_time/PASSIVE.md), no source labels.
Use openings 54, 3, 14 and 1 of [the 96 archived starts](../../experiments/collective_current/phase_transport/half_rate/independent_time/RIM.md),
counting from zero. P and S are 2045 and 1941 at Level 5, or 65157
and 65171 on the patches. In U's own book, a one means C also paid
in the uninterrupted group of receipts containing the specified mark.
The analyzer needs only U's book, these three payer identities and the
ordinal. U's earlier payments do not enter the answer.

From the closure of U's first S intake, one command lasts through its
next S intake including any immediate replies. Each command uses the
same physical sites. It ends with two potential later answers, jointly
readable by U in the next P and S intakes **under passive service**.
Another command can change the answers during those intakes. Write the bits as \(x,y\)
when the answers would be \(1-x,1-y\). The complete paid check of
these two bits uses seven available-job counts and seven first payees
on separate copies. The [four-report derivation](ORDERS.md#permissions)
specifies which local receipts enable which replies, with no opening
number, bit or arm label setting an output.

| Opening | Bits at the first S | U at P4,S4 after TJ | Payments | U at P4,S4 after JT | Payments |
| ---: | --- | --- | ---: | --- | ---: |
| 54 | 00 | 10 | 40 | 01 | 44 |
| 3  | 01 | 11 | 44 | 00 | 44 |
| 14 | 10 | 00 | 40 | 11 | 40 |
| 1  | 11 | 01 | 44 | 10 | 40 |

Read command words from left to right. Count all seven sites' actual
payments from the first S cut through the third S cut, including the
immediate replies. No grants enter these programs. The metering copies
have separate grants. Equal total paid work holds on the two indicated
openings. Individual sites can spend different amounts, including on
those two openings. These are payment counts, with no calibration to
energy or proper time.

## What was tested

Each opening had fourteen programs, under both receiver priorities on
the complete Level 5 sphere and on both Level 202 scans. These are 336
finite arms. The six mountings and priorities per opening are repeat
controls on the same forecast. No sampling claim is needed.

* **Passive null.** RR is two intervals of ordinary native service.
  FF runs the two corresponding intervals with the mounted ordering
  but no caps or extra attempts. Their fourteen compact books through
  the last cut, the intermediate positions in them and the seven
  endpoint purchases agree in every case. F alone checks the one-step
  reading.
* **Active arms.** T, L and J check the individual changes
  \((1-y,x),(y,1-x),(y,x)\). TJ and JT compare their orders. The
  pairs TL, LT and JJ each restore the seven available-job and first-payee
  reports as well as U's two later answers. TTTT also restores the
  reports. TJLJ, the product with the respective inverses, complements
  both bits.
* **Receipt control.** K imposes both caps of J while disabling both
  immediate replies. All four inputs give the same final bits 01.
  The observed replies therefore matter to reversibility. On the larger
  [42-report enrollment](ORDER_LIMIT.md) these permissions could not
  give the same reversible order effect on U's four answers while
  returning all reports to the panel with fixed outside receipt totals.

For each completed program the seven buyers each attempt twelve jobs
on separate copies. Supply a unit only after refusal and retry the job.
The buyer's immediate capacity is twelve minus the number of grants.
The first payee identifies its ready door. All **2,352 bids** agree
with the predicted endpoint reports. The reader also checks 984
reports by ticket accounting, one after the first S and one per
command. The uninterrupted original supplies 624 later answers, all
as predicted. For the four-command words the test takes only P6, the
last primary mark covered by the repeating drive. The complete
endpoint reports still cover both bits. The remaining words use both
of the next two marks.

## Which part is native

[The acquisition](native_orders.py) calls the original preparation and
the native C functions `advance` and `mounted`. The latter grants single
payment permissions. The register chooses the payee by its own hand.
A cap changes the number of permitted jobs. The acquisition makes no
edit to the live stock, hand, tapes or service counter.

Each gated interval replaces exactly two half-services. Even sites
issue first, then odd. The acquisition makes the allowed jobs of each
lane into a list ordered by the payer's issue order and each recipient's
priority. It aborts if these requirements cycle. The two lanes are
disjoint, so no payer receives in its own half-service. The serial
native payments therefore give the specified simultaneous-service
books at all affected sites. For each gated pair the following native
advance is on the correct lane, since two half-services leave the lane
unchanged. The mounted calls do not increment the ordinary service
counter. That counter plays no role in the elapsed-time interpretation.
The only decision for each extra two-payment route uses whether the
triggering receipt actually reached its local buyer in the preceding
intake. A common laboratory stop coordinates the opportunities. Signal
delays for a physical implementation of that stop are unmeasured.

The campaigns stop after 23 lane visits including the issue block
after U's P6. At this point the seven exterior neighbors' complete
unmarked words agree across all fourteen arms of a given opening and
panel. The native run also compares a digest of **all** compact tapes
and their filled lengths outside the seven buyers at this cut. A
separate native queue clears copies of the paused balances and checks
the final holdings, doors and cumulative per-door issues against the
ordinary opening's queue. This continuation check makes no claim of
identical future journals. Complete service to settlement was not
needed for these comparisons.

## Replay

In this directory, using the earlier [rim reader](../../experiments/collective_current/phase_transport/half_rate/independent_time/rim.py), run

```sh
python3 -IBS orders.py
python3 -IBS order_limit.py
python3 -IBS orders_read.py
python3 -IB native_orders.py
```

Only the last needs NumPy and a C compiler. It repeats
all acquisitions and compares the decompressed archive byte for byte.
Add `--record` only to create a missing archive. The SHA-256 of the
970,699 decompressed bytes in [orders.json.gz](orders.json.gz) is
`fd62d7562e2d6a97627b335ea4e4a82bc95c1e05ab743de39044dd63156e86df`.

[The independent reader](orders_read.py) checks the cut positions, every
payment involving the seven sites against both endpoints, priority,
eligibility, caps, extra paths, purchases, passive baseline and later
answers. It reads all 40,608 debits by the seven through the last cut,
including 672 immediate payments. For exterior sites beyond the seven
nearest neighbors the comparison requires the native replay. The
archive contains their combined digest, with no full tapes for them.

The two commands act reversibly on a retained reading on this
preparation domain. They preserve distinguishability of all four
alternatives. Earlier notebooks continue to distinguish histories,
even after an inverse command. A classical permutation model accounts
for every answer. No quantum phase, intrinsic noncommuting measurement
algebra or twelve-port gauge response follows.
