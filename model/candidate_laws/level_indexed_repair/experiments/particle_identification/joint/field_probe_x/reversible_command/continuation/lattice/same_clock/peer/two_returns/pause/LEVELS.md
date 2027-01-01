# Can extra waiting account for the two rhythms?

**2a · Level-indexed repair v0.1.** With nine preparations the
[delay model](PROOF.md) needs at least **72 occupied energy levels**.
The [new releases](sixteen.json.gz) raise that minimum to **136**.
Both numbers are sharp for the tested pairs of bits. Allowing a
separate phase control leaves the 32 positions of the earlier
construction sufficient. These are costs of explanations of the
readings. No observer has weighed the source. The final law is open.

## A prediction made before the releases

Use the [same two placements](../README.md) on the width-five
Level 202 patch. P is 662994 or 1728332. Each counts receipts from
its own H, respectively 662999 or 1728345. Retain the complete
intake and ask whether S paid and whether F paid. After intakes
2, 5, 8 and so on, give F two extra units, stopping after k grants.
Compare independent releases from the same opening.

The [plan](MEMORY_PLAN.md) fixed contacts 57 through 104 and
k = 9 through 16 before acquisition. All **768 pairs** agree with
the forecast across both placements. The slow sequence stays fixed.
The fast sequence advances by k places. A proposed delay of one ninth
of a contact per grant fits k = 0 through 8. At k = 9 it would advance
both sequences by one. It gets **36 of 48 slow answers wrong** at
each placement. No sample independence is assumed.

**Local derivation.** Use the [two branch calculation](../COUNTS.md).
The three donors start with 321 each, enough for all three issues
on each of their first 106 turns even without income. The slow
branch returns to its opening excesses and hands after eight groups.
The fast branch reaches a tuple B after two groups. In order of
excess at F, excess at Y and their two next doors, B is (0,1,1,1)
or (0,1,2,1) respectively. From B, four ordinary groups restore B.
Adding two at F and running **three** groups also restores B.
These finite identities follow by letting the leaf issue first
and then the middle, each through up to three successive doors.

Thus every grant at group \(3k-1\) finds B. Three groups later
the branch is at B again. The free branch reaches the same tuple
at \(4k+2\), exactly k groups later. From the next group the
answers agree at this offset while the inputs continue. Each
primitive cycle has three payments to P. Three is coprime to both
periods. The [reader](levels.py) checks the finite transitions and
the complete payment books separately.

## An exact price in distinct energies

Take m consecutive trials starting at k = 0. Put \(n=\lceil m/4\rceil\).
Use the same sharp autonomous quantum predictor and the same
time-independent Hamiltonian for every trial. Successive reference
contacts have proposed duration \(\delta>0\). Trial k is just the
original state advanced by \(ks\delta\), with one fixed s. No upper
bound on s or return of the hidden state is needed here.

P's eight consecutive pairs distinguish two starting positions
whenever the contact difference is nonzero modulo eight **or**
the grant difference is nonzero modulo four. Require this test at
all lags through \(8n-1\). The reserved 48 readings allow lags through
40. They suffice for all three rows.

| Trials m | Largest required lag | Minimum occupied energies |
| ---: | ---: | ---: |
| 8 | 15 | 64 |
| 9 | 23 | 72 |
| 17 | 39 | 136 |

**Proof.** Write \(X=(E-E_0)\delta/h\). In the probability law of
the initial energy let \(z=\exp(2\pi i X)\) and \(w=\exp(2\pi i sX)\).
Consider the following functions with the usual mean square inner
product on that law.

\[
 z^j w^k,\qquad 0\le j<8n,\quad 0\le k<m .
\]

Functions from different classes \((j\bmod 8,k\bmod 4)\) are
orthogonal. Indeed their inner product is the expectation of the
relative time translation. A common later question has distinct
certain answers. The [orthogonality argument](PROOF.md) applies
also to mixed states. For finite energy support the dimension of
this function space is the number of distinct occupied energies.
Infinite support already meets the lower bound.

* If \(w^4\) takes at least n values, keep \(0\le j<8\) and
  all m choices of k. Within a class the functions differ by
  successive powers of \(w^4\), at most n of them. They are
  independent since a nonzero polynomial of degree below n cannot
  vanish at n distinct points. This gives **8m** independent functions.
* Otherwise isolate one occupied value of \(w^4\) by a polynomial
  in \(w^4\) of degree at most \(n-2\). For example take a product
  of linear factors vanishing at all the other values. Multiply
  this polynomial by the displayed functions for \(k=0,1,2,3\).
  The largest k used in the expansion is \(3+4(n-2)<m\).
  Each expansion stays within one class. If \(z^8\) takes at
  least n values on this part, the same polynomial argument in
  \(z^8\) now gives \(32n\ge8m\) independent functions.
* In the remaining case also isolate one value of \(z^8\) there
  by a polynomial of degree at most \(n-2\). Multiply both filters
  into the functions for \(0\le j<8,\ 0\le k<4\). All powers
  remain in range. This would give 32 nonzero orthogonal functions
  at fixed \(z^8,w^4\). But the possible differences u of X from
  a fixed solution obey \(8u\in\mathbb Z\) and \(4su\in\mathbb Z\).
  The full solution group for u is a subgroup of
  \(\tfrac18\mathbb Z\), hence cyclic. Its image in the pairs of
  eighth and fourth roots of unity has order at most eight, since
  every element raised to the eighth power is the identity.
  Thus there are at most eight different pairs \((z,w)\) on that
  part. Functions of the pair cannot have dimension 32.

To attain the bound use the [Fourier construction](PROOF.md) with
\(X=\ell/8,\ 0\le\ell<8m\) and \(s=1/m\). The position at contact
index j in trial k is \(jm+k\bmod 8m\). Giving each position its
recorded pair is consistent throughout the window. The construction
uses a supplied readout and a different delay for each table size.

## How much of the lag test is needed?

For this question alone keep **only** the zero overlaps witnessed
at lags through L, with \(L\ge7\), \(m\ge4\) and unrestricted
delay. The exact minimum number of occupied energies for those
equations is

\[
 \min\{8m,\,4(L+1)\}.
\]

The upper example for the shorter test need not reproduce other
readings outside its lag range. In particular this formula does
not limit what can be learned by other tests on the same book.

Use the proof above with \(0\le j\le L\). Its first case is
unchanged. Otherwise isolate one value of \(w^4\) as before.
Let \(b=\lfloor(L+1)/8\rfloor\). If at most b values of \(z^8\)
occur on this part, the second filter needs degree at most \(b-1\).
Even with all eight residual powers of z, the largest index needed
is \(8b-1\le L\). The contradiction with 32 orthogonal functions
still follows. So there are at least \(b+1\) values. Each residue
class of j through L has at most \(b+1\) members. The polynomial
argument now gives independence of all \(4(L+1)\) filtered
functions for \(0\le k<4\).

For attainment the original \(8m\) clock works. Alternatively use
\(4(L+1)\) equally occupied Fourier levels, with one contact moving
one position and each grant moving \(L+1\). If the grant difference
is nonzero modulo four, cancelling that displacement needs at least
\(L+1\) contacts. Otherwise every nonzero tested lag gives a nonzero
displacement. In both cases each required overlap vanishes.

Thus lags through 33 already force 136 levels for 17 preparations.
At lag 32 only 132 are forced by these equations. The 48-contact
window gives lags through 40 by eight consecutive comparisons,
so this particular test alone can require at most 164 levels,
however many grant counts are added.

## A longer check and a limit on the explanation

After choosing the original window we also checked contacts 57
through 192 on the same books. P still has one H payment per complete
group. The witness condition holds through lag 128. For a delay
between zero and eight contacts the [nearest-lag argument](PROOF.md)
now gives

\[
 \mathbb{E}X>17/4 .
\]

Indeed two of the 17 fractional parts from 0 to \(16s\) have
circular separation at most \(1/17\). Thus \(|rs-j|\le1/17\)
for some \(1\le r\le16\) and \(0\le j\le128\).
If r is divisible by four and j by eight, halve both until at
least one divisibility fails. The differing answers force a positive
separation t and zero relative overlap. Hence \(t\mathbb E X\ge1/4\).
Equality at the stated threshold would require X supported on
0 and \(17/2\), incompatible with zero overlap at lag two.
The later contacts are a check on the records. The opening reserve
alone does not guarantee their supply.

There is also a consequence for a proposed **fixed** clock across
arbitrarily long such experiments. The branch identities apply to
each finite window given sufficient donors. For a window ending
at group J, \(3J+1\) units per donor suffice. This is a calculation
on the finite rule with scalable reserves, beyond the measured
range. No infinite release is assumed.

For any fixed finite delay s choose m as large as needed, and enough
groups after the final grant for lags through \(\lceil (m-1)|s|\rceil\).
The same argument puts two different required answers within
\(1/m\) contact of one another. Even if each answer may be wrong
with probability at most \(\epsilon<1/2\), the probability of one
outcome must change by at least \(1-2\epsilon\) there. This is
impossible for one uniformly continuous response as m grows.
A fixed quantum state under a strongly continuous unitary group
has that continuity for every fixed effect. The trace distance
between two translates depends only on their separation and tends
to zero with it, by finite rank approximation of the density matrix.
This argument permits infinite energy support. It leaves open
different initial predictors, a changed contact calibration, a
separate control or a delay that depends on the trial.

Run `python -IBS levels.py` here. After the [earlier replay](README.md#replay),
`python -IB extend.py` repeats the 16 new releases with both orders
of independent work and compares the decompressed books. Their
SHA-256 is `2ea35daa3ac54b23ccd3be648afc5ed896d68da3c0b888cac89f03c1783b0722`.
