# How often can one pair release work?

**Two successive payments tell five observers whether a vacancy
made a net circuit.** With the preparation below, one unit of
work is released repeatedly without any further injection. Each
release uses previously stored work. Both directions recur, with
no fixed interval between them.

[Calculation](repeated_release.py) · [Bounds](repeated_release.json) ·
[All surviving pairs](REMAINING_PAIR.md) · [Two outside receipts](SPLIT_RELEASE.md).
Run `python -B -m model.candidate_laws.duet.openwave.repeated_release`
from the repository root.

## 2a · Which observers see the release?

On the twenty-home sphere start with vacancies at 0 and 3, doubles
at 1 and 10, and singles elsewhere. Start with blank edges and
one unit of spare reserve in halves. To reproduce the direct
receipts, place a half each at 3 and 4 and give all homes $e_4$.
The bounds allow any placement of those halves and arbitrary hands.
Use all free offers.

The five members of face 0 keep their questions on that face,
including waits. Mark a release when the face comparison gives a
unit to one of them. Use the orientation $0,1,2,3,4,0$. Record
$s=+1$ or $-1$ according to the sign of the incoming oriented sum.
All five see the same question, payment and sign. The gap counts
questions on that face **after** one release through the next,
including that next release. Each participant can count them
independently, even if it has many other questions.

One pair cancels almost surely. No release can precede this first
cancellation, since the four loads leave at most one unit for edges.
The [remaining pair calculation](REMAINING_PAIR.md) gives 34
possible combinations of loads and signed edges thereafter.
Only face 0 can release. At release the load cost is two and the
edge cost three. This accounts for all five units above the floors.
**Every home is at the floor immediately before release.** The
edge cost falls to two, exactly funding the two halves now available
at the payee. In the equal-cost control with the second vacancy at
4 instead of 3, a pair still survives, but no face pays this way.

## 2b · A prediction held out from the payment record

Predict the net signed crossings from the two endpoint comparisons
alone. Then check them independently on the five members' matched
lists of load changes between those releases. The surviving double
cannot enter this ring. Count the vacancy crossing each edge in the
listed orientation as $+1$ and in reverse as $-1$.

| Previous release | Next release | Net counts on 01, 12, 23, 34, 40 | Fewest moves |
|---|---|---|---:|
| + | + | 1, 1, 1, 1, 1 | 5 |
| + | − | 0, 0, 0, 0, −1 | 1 |
| − | + | 0, 0, 0, 0, 1 | 1 |
| − | − | −1, −1, −1, −1, −1 | 5 |

The only incoming edge words at a releasing question are
$(1,0,0,1,1)$ and $(0,-1,-1,0,-1)$ in ring order, with the other
edges zero. The first has the vacancy at 0 and the second at 4.
A release subtracts $s$ on each oriented edge, leaving signed sum
$-2s$. Up to the next release only actual crossings change these
labels. Subtract the earlier outgoing word from the later incoming
one. The sum of counts is $3s_{\rm next}+2s_{\rm previous}$.
The checker verifies each word difference and separately finds a
path attaining its minimum move count with payments allowed.

Extra trips can cancel in the net counts. The sum of work spent
on **all** odd displacements, including refunds with their sign,
is one between consecutive releases. It is the rise of squared
edge cost from two back to three. Thus the observers can see the
same unit of work restored with very different net motion.
They cannot infer a persistent direction of circulation from the
amount alone.

## 1 · Bounds independent of the hands

Conditional on any completed release, including the payee and
the whole past, the following strict bounds hold.

| Previous sign | Expected gap in face questions | Probability next sign is positive |
|---|---:|---:|
| − | 2,200 to 3,300,000 | .0200 to .9995 |
| + | 480 to 3,000,000 | .0005 to .9000 |

These are conservative enclosures. They do not order the two
mean gaps. Both continuations have probability above .0005 after
either release. In particular any finite word of signs recurs
almost surely by repeated conditioning. A run of any finite number
of face questions with at least one wait on each also has a uniform
positive chance, since the largest hand score is below the floor.
There are arbitrarily long gaps almost surely. This excludes an
exactly periodic record of releases on this clock. A periodic
underlying signal with missed detections would require its own test.

### What the checker certifies

At squared edge cost $F$ there are $2(3-F)$ spare halves. The one
ledger at cost one has 8,855 placements, the seven at cost two have
210 each, and the 26 at cost three have one each. The checker keeps
all 10,351 possibilities. It lists every directed payment, funded
move and releasing comparison that changes this description up to
the next release. Other outcomes can change the hands.

Write transition probabilities in units of $1/600$. An oriented
reserve offer has weight 1, a moving load setting 6.5 and a
specified face with all payee choices summed 12.5. For $k$ homes
with summed price $q$, the all-ready factor lies between

$$ e^{-q/16}\quad\text{and}\quad e^{-(q-k\gamma)/16},
\qquad \gamma=(3+\sqrt5)/2 . $$

The bounds follow from the local filter eigenvalues on every past.
Allow every transition weight to vary separately in its interval.
This includes changing hands and post-measurement branches.
There is no assumption that the reduced records form an autonomous
Markov chain.

For each upper bound find a bounded function $v(x)$ with

$$
 b+\sum_{x\to y}
     \max_{r\in[l_{xy},u_{xy}]}r\big(v(y)-v(x)\big)\le0
$$

at every nonterminal configuration. For a lower bound replace
the maximum by a minimum and reverse the inequality. For the gap
take $b=12.5$ and both boundary values zero. In fact the conditional
mean increment of the face count on each proposal is exactly
$12.5/600$, whether or not a release occurs. For the probability
take $b=0$ and boundary values zero and one for negative and
positive releases. The ten starts put both spare halves at one of
the five payees following each possible sign.

The program uses sparse linear solves to suggest the functions.
It rounds their values to integer multiples of $10^{-4}$ for time
or $10^{-14}$ for probability. For the exponential bounds it uses
rational alternating Taylor sums through degrees 19 and 20, a
checked upper bound for $\sqrt5$ and outward rounding to multiples
of $10^{-12}$. It verifies the inequalities by integer arithmetic
on all 103,394 transitions. The reported bounds depend only on
the inequalities and the values at the ten starts.

Summing the inequalities in conditional expectation up to release
or a finite cutoff gives the stated bounds. The nonnegative time
upper function is everywhere below 3,300,000. It bounds expected
face counts to the cutoff and hence the expected number of
proposals to release by 48 times that amount. Release is almost
sure, so the bounded terminal remainders vanish as the cutoff
increases. From any unfinished record with one pair, the chance of
no release in the next 6,600,000 face questions is at most one half
by Markov's inequality. Twenty such blocks reduce the bound below
$10^{-6}$. Proposal counts serve only this probability calculation.

## Which comparisons remain open?

On [sixty short orders](SPLIT_RELEASE.md) the payee can send both
halves to different outside observers who confirm their balances
at a shared question. Repeated releases give repeated opportunities
to see this happen. At every release the prescribed short continuation
has a common positive lower probability. Take successive attempts
after finishing or abandoning the preceding finite comparison.
They succeed infinitely often almost surely.

These records support a self-starting local source and measurable
signed circulation. Classical transfers of stored work account for
the two receipts. The calculation leaves open a beat at rest energy
divided by $\hbar$, a magnetic moment with a calibrated field
response, and radiative modes with polarization and flight time.
