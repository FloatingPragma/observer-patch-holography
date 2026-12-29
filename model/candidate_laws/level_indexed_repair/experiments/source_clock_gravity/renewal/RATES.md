# What the counting convention changes

Use the [recorded questions](README.md) with independent fresh
openings. Let X and Y have payment probabilities u and v. The two
payers choose their own first doors independently. A working payer
with one or two spare units reaches a chosen neighbour with probability
1/3 or 2/3 respectively. Retaining first issues through two doors at
the receiving station supplies a fair bit with probability 2/3,
independent of both payers.

## 2a · The clock per appointment

Write \(a=u(1-v)\) and \(b=v(1-u)\). The retained answer is plus
with probability \(p=a/(a+b)\), and a pair differs with probability
\(d=2p(1-p)\). For unrestricted tallies the mean time to a tick
in couples is \(1/\sqrt d\) for positive d, as proved below.
The number of couples per appointment tends to \((a+b)/3\).
Thus the tick rate per appointment is

\[
 \frac{\sqrt{2ab}}3 =
 \frac{\sqrt{2u(1-u)v(1-v)}}3.
\]

Changing either payer from one to two spare units preserves this
rate. The same cancellation holds for **any number of independent
payers** if a detector keeps a particular pattern and its complement.
The product of their probabilities is the product of \(u_i(1-u_i)\)
over the payers. Changing a probability to its complement leaves that
product fixed. This statement concerns the chosen observation window.
If arrivals depend on one another the factorization needs a new check.

There is an exact finite control. Rotate the first door at 2 by one
place while increasing its stock from two to three. Every neighbour
who was paid now goes unpaid and conversely. No other payment into
the three observation windows changes. The single-payer question
and the question accepting both or neither exchange their masks.
The accepted signs flip together. Every pair comparison survives.
The sum of the two separate tick counts is invariant on each such
coupled sequence, at any memory size. Independent uniform starting
doors make this a distributional symmetry. The paired seed trials
hold the first door fixed and do not impose this coupling.

## Return and range

Between unlike answers the difference of the two tallies moves by
−1, 0 or 1 with probabilities 1/4, 1/2 and 1/4. This is the location
of a fair walk after every two steps, divided by two. Its probability
of return to zero at step n is \(c_n=\binom{2n}{n}/4^n\).
The probability of avoiding zero through n steps is the same. Indeed,
if F is the generating function of first return, splitting at the
first return gives \(G=1+FG\) with
\(G(z)=\sum_{n\ge0} c_n z^n=1/\sqrt{1-z}\).
The generating function of avoidance is
\((1-F)/(1-z)=G\). A tick requires either unlike answers or a
return. The mean wait is the sum of survival probabilities
\(\sum_{n\ge0}(1-d)^n c_n=1/\sqrt d\). Clearing starts a fresh
cycle. When d is zero the mean wait diverges, so the asymptotic
rate is zero by truncating the waits at arbitrarily large finite
bounds.

A different reader counts each new position **before** a pair, starting
at zero, and forgets the visited set only after unlike answers.
Given the last k pairs since the latest unlike pair (or start),
the chance of a tick on the last pair is \(c_k\). For k zero
the preceding unlike pair has already forced a tick. The chance of
a new position just before the next pair is also \(c_k\), by reversing
the k increments and testing avoidance of zero. Therefore the expected
number of new positions in the first N+1 couples equals one plus the
expected ticks through N. With positive d the independent blocks
ending on unlike answers have finite mean, so the long-run rates
agree. With zero d the range grows sublinearly by the strong law for
the mean-zero walk. The two counts need not agree on an individual
record.

## A bounded memory produces a different rate

Keep the difference modulo m. Now equality means visiting zero on
a cycle. Let \(G_m(z)\) sum the discounted probabilities of being at
zero. Again the mean time to a tick is the survival sum
\(1/[dG_m(1-d)]\) for positive d. To compute it, write \(g_k\)
for the discounted visits to k on the integer line. It obeys

\[
 (1-z/2)g_k-\tfrac z4(g_{k-1}+g_{k+1})=\mathbf1_{k=0}.
\]

The bounded solution at \(z=1-d\) is
\(g_k=\rho^{|k|}/\sqrt d\) with
\(\rho=(1-\sqrt d)/(1+\sqrt d)\). Substitution checks the recurrence
and a bounded difference must vanish since \(z<1\). Summing at the
multiples of m gives the tick rate per couple

\[
 R_m(d)=\sqrt d\,\frac{1+\rho^m}{1-\rho^m}.
\]

At zero the mean return is m. This follows by increasing z to one
in the survival sum, or from the finite return equations.
For m equal to three the rate is \((1+3d)/(3+d)\). The change
from \(d=1/2\) to \(8/25\) therefore gives an appointment ratio of
\((5/4)(49/83)/(5/7)=343/332\). With **every** finite m the ratio
exceeds one because the correction factor increases as d decreases.
[Exact checks](memory.py) solve the finite waiting equations independently.

More generally, on this rational independent input no fixed finite
machine with rational transitions and integer tick outputs achieves
the unrestricted clock's absolute limiting rate at the first dose.
The combined memory has a finite rational transition matrix. On each
recurrent class the unique stationary distribution solves rational
linear equations, so the time average of a bounded reward is rational
there. Transients do not change it. The unrestricted rate at the
first dose is \(\sqrt{8/729}\), irrational. This obstruction concerns
exact absolute counts in the limit. It does not bound the accuracy
of a finite approximation or exclude an exact rational rate ratio.
