# Can the same detector see a colour return on a longer guide?

**2a with 2b registration.** All 62 directed four-home routes of the
[local echo panel](../echo/README.md) return the tag to its starting
address after twelve complete periods. The five-home return probability
at that time is only 176069/2097152. Seeing the tag again and seeing it
at the original address are two different claims.

[Exact calculation](return_test.py) · [All lengths and starting positions](returns.json) ·
[Native release check](test_returns.py) · [Independent review](REVIEW.md)

## Experiment

Use the [registered v5 offers](../../cloud/receipts/level202-r13952/catalogue/central.json)
and the [manifest and clock convention](README.md#replay) of observer 0.
Take every simple path between ordered distinct addresses on its connected
central panel. Each isolated path is a separate simulated preparation.
Supply singles with colour 1 everywhere except for one colour 2 at the
sending end. Internal links start blank. Hold outside contacts fixed.
The primary leaves every colour in place because the loads agree.
Compare the terminal colour records on independent releases. One period
completes each contact once in its local order. The end counts one visit
per period. Each interior home counts two. These are local matched
records. The path and assignment are supplied.

## Finite implication

Since all charges agree, the links stay blank. Within the one-tag sector
a contact changes only two amplitudes. Its matrix is

$$
B=\frac12\begin{pmatrix}1-i&1+i\\1+i&1-i\end{pmatrix}.
$$

It follows by exponentiating the [registered swap term](../../SPEC.md#release-and-detection).
Exactly one detector reports the distinct colour at any stop. A frozen
tag would pass that check too. The return experiment also asks what
happens if another observer records the location.

For each permutation of the three edges and each of four launches the
[integer calculation](return_test.py) multiplies real and imaginary
numerators and doubles their common denominator per edge. It checks
normalization after each period. After twelve periods **every column**
equals its initial column, including the phase. Disjoint edges commute.
Thus the result repeats at all multiples of twelve. A frozen tag fails
at the first split and a fair classical exchange fails at recovery.

Copy the location once at a count with sharp probabilities $p_j$ and
ignore the result. Complete the same sequence to the next multiple of
twelve. Since the remaining operation inverts the prefix, the return
probability is $\sum_j p_j^2$. Immediately after the first split this
is ½. For any two consecutive whole periods at least one return loses
at least ½. This follows by scanning the twelve adjacent pairs in every
order and column. Errors smaller than ¼ per compared frequency preserve
the sign at that stop. The [kernel check](test_returns.py) carries the
phase of the contact sequence through the measurement. Restarting at
the first layer changes the result.

Of 678 directed routes, only the 32 two-home and 62 four-home routes
give a certain launch-end return at twelve periods. All other lengths
remain in the receipt. This is a follow-up to the
[clock pilot](../echo/RETURN_PLAN.md). It makes no assumption that the
actual settled sphere scheduled repeated exposure or supplied these
terminal readings. The [archive-based trial](README.md) tests a
different origin and a specific pair.

Run `python -B -m model.candidate_laws.reciprocal_seam_v5.openwave.row_04.return_test`
from the repository root.
