# Can repair make progress while a unit just changes hands?

Yes. The [sum of account gaps](README.md) can stay fixed when the
payment moves to another occupied station. The following integer
strictly decreases on **every issue and receipt**. It is a termination
proof for ordinary level-indexed repair v0.1. It measures no physical
duration. The final law remains open.

## 1 · Weights from the contact map

Let d be the minimum number of doors from a working station to a
collector. This is finite by hypothesis. Let L be the largest d.
A collector gets weight zero. At i set

\[
 w_i=\sum_{r=1}^{d_i}3^{L-r},\quad P_i=3w_i,\quad
 c_i=3w_i-\sum_{j\text{ on a door of }i} w_j .
\]

Count each of the three doors. One neighbour has distance \(d_i-1\).
Each of the other two has distance at most \(d_i+1\), by reciprocity
of working contacts. The drop to the nearer neighbour is
\(3^{L-d_i}\). Each possible rise is at most a third as large,
or zero at the last distance. Thus \(c_i\) is a positive integer.

Choose a nonnegative integer on each hand position h. Its increment
on paying the door to j must be

\[
 \Phi_i(h+1)-\Phi_i(h)=P_i-P_j-c_i .
\]

The three increments sum to zero. Accumulate from zero and subtract
the minimum of the three values.

## 2b · Verify one entry at a time

At a causal cut let \(x_i\) be the number of unspent units above one
at i. It is determined by the opening, local receipts and local
debits. Let F contain the working tickets issued but not yet heard.
Use

\[
 M=2\sum_i(P_i x_i+\Phi_i(h_i))+
     \sum_{(i\to j)\in F}(2P_j+1).
\]

A working issue reduces the local contribution by \(2P_j+2c_i\)
and adds \(2P_j+1\) in flight. Its net drop is \(2c_i-1\). A collector
issue drops \(2c_i\) directly. A receipt removes \(2P_j+1\) and adds
at most \(2P_j\). Hence M decreases even between the two entries of a
transfer. It need not vanish at settlement. Agreement is tested by
the separate budget equality. Empty service checks are not repairs.
The argument uses no fitted clock and no advance knowledge of the
number of future repairs.

On the ordinary whole Level 0 opening the [checker](rank.py) follows
6,254 entries and finds a drop from 76,746 to 4,166. On Level 1 it
follows 154,510 entries from 247,663,920 to 3,446,206. Reversing the
independent traversal within the issue and receipt groups preserves
both endpoints. The [Lean inequalities](SettlementAccounts.lean) check the
working issue and receipt drops given the local weight equations.
