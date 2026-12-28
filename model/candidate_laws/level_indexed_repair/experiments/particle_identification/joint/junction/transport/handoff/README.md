# Moving both readings by one contact

**A single change to the opening door lets U transfer one extra unit
and its whole signed reading to S.** This works for all 105 working
contacts entering the 36 signed stations of the [Level 202
calibration](../../../../charge/README.md), under both priorities.
The extra unit can move again. The whole signed difference cannot
follow it to a new station at clearance.

## 2a · What U and S read

Use Level Indexed Repair v0.1. The final law remains open. Work is
the ability to pay a task. The sign is the conserved ternary reading
on this chart. The apparatus supplies the preparation and copies for
task challenges.

Choose a neutral neighbour U of S. Give U one resident and aim its
ready door at S. Compare with a vacant U pointing **one door ahead**.
In both preparations S is vacant and points to U. All other stations
start vacant with the same doors. Give each U one grant. Only the
occupied U pays. It pays S once and the two doors at U now agree.

On separate disposable copies before and after the grant, read the
[three task prices](../../../../charge/transfer/README.md) at U.
At S try one grant, then two on a fresh copy. A return to U on the
one-grant challenge measures one resident. A return only on the
two-grant challenge measures a vacancy. This works even at the
three S with a collector on another door. Check both ends of each
working payment. Each challenge starts from the indicated cut.

| Comparison, occupied minus vacant | Work at U, S | Sign at U, S |
| --- | --- | --- |
| Before the common grant | 1, 0 | q(S), 0 |
| After clearance | 0, 1 | 0, q(S) |
| Same opening door at U, before grant | 1, 0 | 0, 0 |
| Same opening door at U, after clearance | 0, 1 | −q(S), q(S) |

For a neutral U the door offset falls by q(S) when U pays S.
The advanced vacancy therefore puts q(S) in the initial difference.
Leaving the vacancy unturned gives the **same paid ticket** from U
to S and the same final price at S. It leaves an opposite sign at U.
Turning the occupied U too sends its payment to the next neighbour
instead. S then needs two grants. The [books](books.json.gz) contain
four preparations per contact and priority, 840 in all.

## 1 · Why the transfer stops here

Allow any common background of residents elsewhere and any finite
common funding. Compare terminal holdings and doors. Move grants to
the opening as in the [payment count proof](../BALANCE.md). Process
the same payments until the occupied U can first pay. If it never
can, the difference remains at U. Otherwise perform just that one
extra payment to S. It aligns the doors and holdings at U and leaves
precisely one extra unit at S. Every other door agrees.

Now replay any clearing order of the less funded arm, then follow
the single surplus from S. The [all-length exclusion](../BALANCE.md)
applies. At clearance any station holding both the extra unit and the
whole sign must be S. This argument concerns the specified oriented
difference. Reversing the relative door offset, changing the funding
between arms or reading a transient cut requires another comparison.
The experiment supplies neither a propagating species nor a mass.

## Replay

Run `python3 -IBS readback.py` for the bilateral records, prices and
controls. Run `python3 -IB issue.py` with NumPy and the native Linux
service to repeat every trial with four and seven contacts of padding.
Both give the same records. The uncompressed SHA-256 is
`25fe89f4f82087d9fed86025b0300a6279e956931b47be679c3e83f4d5c9d400`.
