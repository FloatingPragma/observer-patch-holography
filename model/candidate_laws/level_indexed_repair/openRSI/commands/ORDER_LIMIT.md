# What breaks on admitting all 42 reports?

[Two reversible commands](ORDERS.md) act on four preparations from the
[seven-buyer panel](../../experiments/collective_current/phase_transport/half_rate/independent_time/RIM.md). A stronger enrollment condition would ask
for a reversible action on U's companion pattern that works on *every*
preparation compatible with the exterior and returns to the same panel.
With input-independent outside receipt totals at the seven sites, such
actions all commute. This includes receipt-triggered internal service.
There is a second obstruction on arbitrary retained readings when the
permission list is fixed independently of the receipts.

## An invariant from prices and first payees

Use a cut just after S, with a resident retained at each buyer and
the same exterior cycle available for subsequent tests. Let \(n\) be
the seven available job counts and \(d\) the seven first-payee indices
in the chart of [ORDERS](ORDERS.md). The 96 archived S5 purchases
give 42 distinct reports. Each one is identified by seven separate
one-buyer experiments on copies. The calculation concerns the effects
of operations on those readings, with no assumption that observers
can inspect an internal service configuration.

Let \(p_i(j)\) be site \(i\)'s payee at index \(j\), and set
\(e_v=0\) for exterior recipients. With \(A\) the internal adjacency
matrix, \(L=3I-A\), form
\[
   z=n+\sum_i\sum_{0\le j<d_i}(e_i-e_{p_i(j)}),\qquad
   r=\operatorname{adj}(L)z\pmod {816},\qquad \det L=816 .
\]
One payment cancels against the next term of the inner sum. On wrapping
a door the discrepancy is a column of \(L\). Thus every issue
preserves \(r\), and any outside input of one unit at \(i\)
adds \(\operatorname{adj}(L)e_i\). A grant counts as an outside input.
The assumptions here exclude hand resets and forced changes of the
three doors. A larger notebook is unrestricted.

The table has 24 residues. Fourteen occur once, five twice, three three
times, one four times and one five times. No nonzero translation
preserves their set. To verify the last assertion, fix one residue
and test its differences to all 24. Consequently any command with
fixed outside input totals by site, returning every report to the
table, preserves each residue. The order and number of internal attempts
can depend arbitrarily on local readings in this assertion.

## U's own future answers

Start at **S3**. The replay follows the actual exterior through twenty
half-services on each Level 5 opening. All seven reports reconstructed
at S3 agree with the seven purchases at S5 on the same opening.
At each of P4,S4,P5,S5 ask whether C pays U. U's own signed book
matches the four predictions in all 96 cases. Starting at S5 instead
would require a further repeat of the exterior to guarantee the
same prediction. On the observed continuations 15 of the 96 disagree
at S7, with no earlier disagreement. The obstruction below uses the
S3 reader, or a supplied continuation with the same drive. There
are four possible words with the S origin fixed. The other reading
tested here is the four successive lists of available jobs at U, B, V
and W. These are the seven price patterns of [CLOCK_BILLS](../../experiments/collective_current/phase_transport/half_rate/independent_time/CLOCK_BILLS.md)
at fixed origin, in a different normalization. U's available count
minus one gives its companion bit.

For a reading value \(w\), collect the set of residues on which that
value occurs. If an operation on reports induces a permutation of
the readings, the residue support of \(w\) is contained in that of
its image. Going around each permutation cycle proves equality. For U
these support equivalence classes have sizes 1, 1, 2. For the joint
reading their sizes are 1, 1, 1, 1, 1, 2. Thus all such reversible
actions commute. For instance, the four-reading operation T of
[ORDERS](ORDERS.md) cannot be extended to a permutation of U's answers
on this full domain under the stated input and endpoint conditions.

## Any finite reading with fixed permissions

Now require fixed site quotas, service order and outside inputs,
all independent of the opening. Within each residue compare reports
by their cumulative issue counts as in [ORDERS](ORDERS.md). To compute
the signed difference of those counts from \((n,d)\) to \((m,e)\),
advance each site by \(a_i=(e_i-d_i)\bmod 3\) jobs in \(0,1,2\),
formally allowing debt. Call the resulting balance \(n'\).
The unique signed difference is
\[
 a+3L^{-1}(n'-m).
\]
The full-turn term is integral by equality of residues. Concatenation
adds these differences by uniqueness. Declare the first report below
the second when the difference is nonnegative in every coordinate.
This is a partial order and the cumulative count argument in ORDERS
makes every fixed-permission command monotone.

In each of the 24 classes there are no three pairwise incomparable
reports. A periodic orbit of a monotone map of a finite ordered
set is an antichain, since any strict comparison between iterates would
cycle to a strict comparison with itself. Thus every eventual period
is one or two. If a command induces a permutation of *any* retained
reading of these reports, its square fixes that reading. Indeed every
initial report reaches a periodic one and the induced permutation
can be inverted back to the original reading. The same applies to
compositions. For two such permutations \(f,g\),
\(f^2=g^2=(fg)^2=1\), so they commute.

Run `python3 -IBS order_limit.py` with
[orders.py](orders.py) adjacent. This checks the residue, support and
order counts from the archive. The exclusions concern the 42 reports,
the fixed S origin and the named operations. They do not exclude a
different domain, additional memory retained across calls, a change in
outside inputs conditional on a reading, or the smaller controlled
experiment.
