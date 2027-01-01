# Can an extra clock reading rescue the completed turn?

**2a and 2b · Level-indexed repair v0.1.** Suppose a gate can read
an extra record before the question is chosen. It might be a clock
reading, a history of echoes or several reports together. Two tests
on the [six balanced preparations](../PROOF.md) suffice to show
when this record cannot improve the [completed gate](README.md).
Its best score then stays **33/40**. Dropping the sixth preparation
opens a way to score **9/10** without turning a source.

## What an observer would test

At observer 1028 on complete Level 4 or 32674306 on either bounded
Level 202 collar, use the completed straight preparation. Mix the
two poles equally within each of Z, L, R, M, N and T. On separate
trials request setting 0 or 7. In each setting compare the **joint**
distribution of the proposed record and all three signs, in branch
order, across the six pools. Keep the two settings separate. The
buyer can sort the signs by the payers of the first three receipts.

The test applies to a finite record available without changing the
ordinary straight questions. Its distribution conditional on the
physical writing instructions must be the same in every enrollment.
Include all advance information the controller can use, including
any shared random seed. Require the signal to be available before
the question even on trials where the buyer skips the gate. Retain
the one-copy, first-payment and fixed-detector conditions of the
[completed comparison](README.md#scope-of-the-upper-bound).

If the six distributions agree at both settings, no such record
can improve the score. This is an exact implication for the
registered census. A finite sample with unresolved discrepancies
would need error bounds. A clock that changes the writing itself,
or a new memory that survives the first payment, needs a different
test. The final law remains open.

## Why two settings suffice

Write x for the three first signs as bits and v for the three bits
saying which pairs disagree. At setting q the straight reading is
\(y=x\oplus(q\mathbin{\&}v)\). For fixed v in a balanced pool,
x is uniform on the eight triples. The [enrollments](../device.py)
give these frequencies of v, in sixteenths.

| Pool | 1 | 2 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Z | 2 | 2 | 2 | 2 | 8 |
| L | 4 | 2 | 4 | 2 | 4 |
| R | 2 | 4 | 2 | 4 | 4 |
| M | 2 | 2 | 4 | 4 | 4 |
| N | 4 | 4 | 2 | 2 | 4 |
| T | 2 | 5 | 4 | 1 | 4 |

For one possible extra reading let \(f_v(x)\) be its conditional
probability on a ticket. Fix q and y. Multiply the matrix of
frequencies by the column with entries
\(f_v(y\oplus(q\mathbin{\&}v))\). This gives the six probabilities
of the reading conditional on y. They must be equal. Since the
matrix has rank five and each row sums to one after normalization,
the column must be constant.

At q = 0 this gives \(f_v(x)=g(x)\). At q = 7 it says that
\(g(y\oplus v)\) is independent of v. The differences of the
five splits generate the three bits. For example, relative to 1
the differences 3, 4 and 6 are independent. Thus g is constant.
This holds for every possible reading. The entire public record
can be replaced in distribution by independent randomness, which
the completed bound already allows, including for adaptive gates.

One probe is insufficient. Imagine disclosing x. The test at
zero passes since both copies of x are uniform and equal. At 7
the buyer could combine x with y to learn the entire split, then
answer every sharp question. The record by itself looks equally
random in every pool.

The order of the signs matters. Suppose only the product is
compared with the extra record. Disclose the low bit of x. The bit
and the straight product are independent and uniform at all eight
settings in all six pools. Yet a gate committing pair zero to its
second member and pair two to its first can use this bit. Let the
remaining pair answer according to the requested detector. Given
the ordered result and the extra bit the buyer chooses the more
frequent pole. This scores 64, 64, 64, 40 and 48 out of 64, or
**7/8**. The full comparison would detect the leak at setting zero.

## How much can the five sharp pools miss?

Require joint agreement on the five sharp pools at settings
0, 1, 2 and 4. Their matrix has rank four. Its null space is
spanned by \(h=(1,-1,-1,1,0)\). For fixed q and y the column
must be a constant plus a multiple of h. At zero this makes
\(f_1=f_6\) and \(f_2=f_5\) as functions of x. Both pairs of
splits differ in all three bits. The three single-bit questions
therefore make each common function invariant under flipping any
one bit of x. Both functions are constant and their average is
\(f_7\). The [exact check](public_record.py) also tests the shorter
list 0, 1, 7. That list leaves a third degree of freedom.

For every extra reading r we now have
\(f_v(x)=a_r(1+t_r h_v)\), with \(a_r\) its frequency on each
sharp pool and \(|t_r|\le1\). Ignore events of zero frequency.
Conditional on r the split weights in each sharp pool acquire
the factor \(1+t_r h_v\). All eight first triples are still
equally likely at every split of positive weight. The argument
for the [27 gate choices](README.md#why-learning-earlier-signs-cannot-improve-the-bound)
therefore still applies.

Let \(B(t)\) be the best score at tilt t. For each of the 27
choices and each convention for decoding the product the score
is affine in t. Their maximum is convex. Counting the two
possible parities for each question gives

\[
 B(0)=33/40,\qquad B(-1)=B(1)=9/10.
\]

Interpolation from zero to either endpoint bounds the gain by
\(3|t|/40\). The mean of h on T is \(-3/8\), so the total
variation d between T and a sharp pool on the public reading is
\(3\sum_r a_r |t_r|/16\). The same distance holds if the signs
at a fixed straight setting are included. Consequently

\[
 \Pr(\text{correct})\le 33/40+2d/5\le 9/10.
\]

## Why separate checks of randomness can fail

Any independent coins allowed to the gate must be independent of
the **joint** choice of input axis and ticket. This includes all
the coins taken together. Consider a deliberately supplied bit on
the five sharp pools. Use the low bit of x, flip it on split 5,
then flip it again for axes 1 and 2. At axis 0 randomize the last
flip fairly. At axes 4 and 7 omit it.

The result is fair at each axis. It is also fair at every fixed
ticket and pole when the five axes are mixed with equal weight.
Yet it depends on their combination. In the completed protocol
the buyer obtains the low bit of x. Knowing the axis and the extra
bit can now reveal whether the split was 5. Counting the more
frequent pole for each observed triple and bit gives 128, 96,
128, 112 and 112 correct out of 128 per axis, or **9/10** overall.
The [checker](public_record.py) counts both fairness checks and
the scores. This violates the requirement of one common writing
channel and shows why it matters.

## A control using private receipts

The six members of the three pairs each have an initial receipt
whose mask gives that member's sign. Allow these six private
readers to pool their signs. Disclose only a plus for split 1 or 6,
a minus for 2 or 5 and a fair choice on 7. The plus frequency
is one half in all five sharp pools and **5/16** in T.

* On plus use the completed gate and its usual buyer rule.
* On minus leave the source alone and reverse the buyer's product
  at settings 1 and 2 only.

Per pole, in Z, L, R, M, N order this gives 64, 56, 64, 56 and
48 correct out of 64 each. Both poles together score 576/640.
An independent decision to withhold the disclosure and use the
usual gate instead interpolates along the whole bound. Record
withholding as a distinct outcome.

This control combines existing straight and completed records
with an explicitly supplied disclosure. The private readers have
no such channel to the buyer in the experiment. No new gate,
elapsed time or energy is inferred. Run `python -IBS public_record.py`
here to check all three mounts, including the first receipts,
the observed signs and both completed histories for each pole.
