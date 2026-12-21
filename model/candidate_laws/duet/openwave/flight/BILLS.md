# Can a phase measurement tell which record drove the turn?

**The two homes can compute the entire link action from their load
and reserve changes.** On any history of [Duet](../../SPEC.md),
using those bills in place of the incoming signed edge in the
quantum step gives the same probabilities for every later detector
record. Erasing the phase changes measurable probabilities.

[Calculation](bills.py) · [Thirteen comparisons](bills.json) ·
[Native comparison](../../candidate.py) · [Route sum](Transport.lean)

## 1 · Recover the link for both hands

At a shared load question let $a<b$ be the two home labels. Write
$n_a$ for the load and $r_a$ for the reserve in **half units**.
Primes indicate the entries made at that question. When the loads
change, $f=n'_a-n_a$ is either $1$ or $-1$. Both hands cross. Read

$$
d=r'_b-r_a=r'_a-r_b
  =\tfrac12(r'_a+r'_b-r_a-r_b).
$$

The reserve follows the hand across the contact. Subtracting the
opening price at the same home would give a different reading when
the prices differ. For example, a transfer with loads $(2,1)$ and
prices $(15,19)$ can leave $(1,2)$ and $(20,16)$. Then $d=1$.

Let $e$ be the signed edge before the comparison. The edge cost
changes by $(e+f)^2-e^2=1+2ef$ whole units. Each hand pays that many
halves. A moving odd exchange preserves the load cost carried by
each hand. A strict comparison converts a double and a vacancy into
two singles and credits each hand two halves. Consequently

$$
d=\sigma-2ef,\qquad
\sigma=\begin{cases}-1&\text{odd move},\\+1&\text{strict repair},\end{cases}
\qquad e=\frac{f(\sigma-d)}2 .
$$

In the example, $f=-1$ and $e=1$. The signed edge follows from one
paired bill on either kind of exchange. Summing changes on a sequence
of moves gives the [route identity](Transport.lean).

In the score basis the link matrix is

$$
U(e)=\exp\!\left( i e\,\operatorname{diag}
 (1/9,1/9,1/9,-1/6,-1/6)\right).
$$

After any strict sign and the two port turns, the hand from $a$
receives $U$ and the one from $b$ receives $U^\dagger$. Applying
these two matrices before exchanging the hands is the same as
applying them in the opposite slots after exchange. Substituting
the formula for $e$ gives the identical joint matrix even when the
strict sign couples the hands.

## 2a · Why this predicts every later answer

Keep the classical comparison, including affordability, unchanged.
The exchange bill is determined after the ready answers and before
either work or phase detector is read. The reconstructed matrix
therefore requires no future answer. On a wait or a refusal there is
no link action. An accepted hold or quiet contact still applies its
turns. Reserve and face proposals are unchanged.

Start both calculations from the same allowed product opening.
Conditional on a common history the next proposals have the same
law. Their ready filters agree. The argument above then gives the
same joint input to the work and phase analysers, so each branch
has the same probability and, when positive, the same outgoing
rays up to overall phase. This proves the assertion by induction
for every finite history, including histories selected by a stopping
rule on shared records. The argument imposes no upper-sector
restriction on the hands.

## What a different rule would change

For a direct check, offer a load comparison at 1–2. Start with blank
edges, prices $(16,18,20,24)$ at homes 0 through 3 and 38 elsewhere.
Use the two coherent product inputs at 0 and 3 specified in
[`prepare`](bills.py), with upper ray 4 elsewhere. The initial
strict comparison at 1–2 writes either sign. Retain two ready
answers, work labels 3 and phase labels 0. Move the chosen double
or vacancy from 0 to 1 or from 3 to 2, or both. On each approach
retain two ready answers, work label 3 and tag 0. These preparations
have positive probability. A separate floor control starts with
loads $(2,1)$ and six halves at both ends.

At the test question retain all replies. Home 1 and home 2 can
both check the two ready bits, then any work and phase labels in
participant order. Each ready answer advances that home's clock
by one. The [reader](bills.py) compares every ordered branch matrix
with the [signed-edge calculation](../../quantum/instrument.py).
It also executes every index string on the supplied inputs, checking
the conditional probability vectors and the final pair of rays.

| Test | Questions | Index strings per question | Total variation when the link phase is erased |
|---|---:|---:|---:|
| Moving odd | 4 | 18 | .02457 to .03871 |
| Strict | 4 | 228 | .00467 to .01723 |
| Hold, quiet or refused | 5 | 4 | 0 |

The distances compare complete reply distributions, including
waits. The competing rule keeps the same turns, joint sign, prices
and work analysers but replaces both link matrices by identity.
All 1,004 index strings agree with the bill reconstruction to the
numerical tolerances in the reader. These are model probabilities.

**Scope.** The two descriptions still need a classical rule giving
the bills. Duet reads its signed edges to test funding, calculate
those bills and release face work. The calculation establishes an
ambiguity in how to describe the phase response. It supplies no
independent electromagnetic field, mass or propagation speed.

Run `python -B -m model.candidate_laws.duet.openwave.flight.bills`
from the repository root.
