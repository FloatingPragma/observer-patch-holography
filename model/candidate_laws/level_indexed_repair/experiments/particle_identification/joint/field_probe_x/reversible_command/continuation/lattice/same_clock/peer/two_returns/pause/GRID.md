# Can each grant simply delay the clock by a flight?

**2a and 2b · Level-indexed repair v0.1.** On each of the
[three proposed clocks](../CLOCK.md), a grant cannot just advance
the reader by one direct flight. The same holds for any whole number
of those flights up to eight contacts, and for **any** mechanism
giving one certain answer at each elapsed time. Finer offsets can
fit. Even with this new comparison the two nine-position accounts
still disagree by a factor of two about flight. A [finer grid](FLIGHT.md)
lets a single flight explain the shift. The final law is open.

## What we compared

Use the [17 preparations](LEVELS.md) at each placement. At P = 662994
or 1728332, retain six questions per contact. For each of the three
issues return its code. For each of the three possible receipts
return its code if present, otherwise a common absence sign. P can
read the omissions once the next issue group begins. The proposed
grid sets dates for the six questions. The books do not measure those
dates. There is **no** question at an unused position.

This comparison was made after reading the longer records. With
[the same assumptions about P and H](../CLOCK.md#what-the-books-require),
all three grids admit dates for the direct payments through contact
192 on every release, with every other payment taking at least the
direct flight and every local step positive. Each grid fits 13,056
direct payments and the extension checks all 664,975 internal payments
through settlement. The direct payments are included in that total.
This extension places no extra dates on leaf reports.

## Why the number of subdivisions matters

Take T as the proposed contact period and N as the number of grid
positions per contact. The clock step is \(T/N\). Give every trial
one common response as a function of elapsed time, queried at the
proposed dates beginning at contact 57. Grant count k advances the
origin by \(ksT\), with one fixed s. Choosing a separate response,
clock rate or arbitrary additional origin for each trial would
remove this restriction.

The [reader](grid.py) verifies the following from the six answers.
Every release repeats after eight contacts through contact 192.
The full answers agree for counts differing by four grants. Take
any two releases. There is a pair of different answers at a given
lag j in grid positions, \(0\le j\le128N\), exactly when

* j is nonzero modulo \(8N\), or
* the two grant counts differ modulo four.

For the check it suffices to subtract actual question positions
with different answers over an eight-contact period, reducing each
difference modulo \(8N\). Start the earlier question in the first
eight contacts. The later one fits even at the largest lag since
136 contacts are available. Both orders of the releases are tested.

Suppose \(0\le s\le8\), and write \(Ns=a/b\) in lowest terms when
rational. If \(b\le16\), compare trials 0 and b at lag a. The times
can be made identical. Yet \(8N\) cannot divide a while four divides b.
The lag test supplies different answers at that very time.
Thus **at least 17 subdivisions** of a grid step are necessary for
a rational delay. For all three grids a direct flight is a whole or
half step. Even a classical deterministic response fails this test.

## Sharp cost for a quantum clock

Under the [sharp closed predictor assumptions](LEVELS.md#an-exact-price-in-distinct-energies),
replace a contact in that proof by a grid step. The first period
now has \(8N\) positions. The lag bound needed for 17 preparations is
\(40N-1\), already available through contact 104. Use exponents
\(0\le j<40N\) and \(0\le k<17\), with residues modulo \(8N\)
and four. Orthogonality uses only the witnessed pairs above. In the
last case of the proof the cyclic image has size at most \(8N\)
because four divides \(8N\). It cannot carry \(32N\) orthogonal
functions. The other cases give at least \(136N\) occupied energies.

| N | Direct flight / T | Minimum occupied energies | Necessary \(ET/h\) for \(0\le s\le8\) |
| ---: | ---: | ---: | ---: |
| 8 | 1/16 | 1,088 | > 34 |
| 9 | 1/9 | 1,224 | > 153/4 |
| 9 | 1/18 | 1,224 | > 153/4 |

The mean energy bound uses the [longer lag check](LEVELS.md#a-longer-check-and-a-limit-on-the-explanation)
on the fractional parts of \(kNs\). It gives \(ET/(Nh)>17/4\)
by the same lag-two exclusion. E is the predictor's mean energy
above its lower bound.

To attain the dimension and denominator bounds take \(Ns=1/17\).
On \(136N\) equally occupied Fourier levels at spacing \(h/(8T)\),
question position j in trial k lands at \(17j+k\bmod 136N\).
The recorded answers agree at every repeated position. This
construction has \(ET/h=(136N-1)/16\). It supplies the answers
to P's six questions. The payment histories enter separately
in the test of dates.

The [earlier budgets](../CLOCK.md) allow the clock to start with
a different program for each pattern. Requiring every program
to be the same clock shifted by a fixed amount per grant costs
much more. Neither account gives an independent energy measurement
or a physical unit for T. Run `python -IBS grid.py` here.
