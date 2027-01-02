# Why even a perfect two-point fit can fail

**2a · OW-03 and OW-30.** On a single released unit at opening 1744 a
[loop detector](../loops/README.md) predicts 42 joint hits at lag nine.
It fails a test with three readings. Could a different detector work?
On this sample **no nonconstant reading of one payment or two successive
payments** gives the full joint probabilities of the stationary positive
transfer below. Changing the weights of the starting positions cannot
repair that fit while a change of reading still occurs with positive probability.

## What the observers can check

On complete Level 0 clear one grant each at 34 and 37 for opening 1744,
or 33 and 34 for opening 519. Send a single unit from 26. Match each issue
to its recipient's credit. Starting at 25 or 17 respectively, the observers
find [108 different directed working contacts](../README.md), followed
by the first 10 or 14 contacts again before collection. Let each of the
first 108 origins start a word of ten readings. With two payments per
reading this takes eleven successive contacts. The actual continuation
covers every window.

Keep the rule fixed. Reduce the readings to any yes/no question for which
adjacent answers can differ. For the original uniform origin weights,
every nonconstant cyclic sequence has such a question. More generally
require a positive chance of seeing a change within the ten places. This
test of joint predictions allows arbitrary elapsed times per payment.
The proposed transfer steps once per reading.

## Why a change requires 32 palindromes

Suppose the probabilities through length ten have the form

$$
\Pr(b_1\ldots b_n)=\langle\Omega,E_{b_1}T E_{b_2}T\cdots T E_{b_n}\Omega\rangle,
\quad 0\le T\le I,\quad T\Omega=\Omega.
$$

Here $\Omega$ is a unit vector, $T$ is self-adjoint, and the same two
positive effects $E_0,E_1$ sum to the identity at each position.
Summing over a reading replaces its effect by the identity.
Put $A=\sqrt T E_0\sqrt T$ and $B=\sqrt T E_1\sqrt T$. These positive
contractions have sum $T$, and products of them between the stationary
vectors give the same word probabilities.

A change implies $\langle\Omega,B A\Omega\rangle>0$ by stationarity
and reversal. Therefore for every positive $m$

$$
\langle\Omega,B A^m\Omega\rangle
=\langle\Omega,(I-A) A^m\Omega\rangle>0.
$$

Indeed the spectral measure of $A$ on $\Omega$ has positive mass
strictly between zero and one by the case $m=1$. The same argument
works with $A$ and $B$ exchanged.

Start any product at its right end. Its first run of identical letters
and its first switch therefore give a nonzero vector. Every further
switch also works. If $u$ is in the range of $A$ and $Bu\ne0$, then
$\langle u,B^m u\rangle>0$ for every positive $m$. Thus $B^m u$ cannot
belong to the kernel of $A$, which is orthogonal to its range.
Consequently $AB^m u\ne0$. Induct, exchanging the two letters at each
switch. Repeating the last letter also preserves a nonzero result by
positivity. In particular every five-letter product $W$ gives
$\|W\Omega\|^2>0$. These are the probabilities of all 32 ten-letter
palindromes.

## The windows cannot contain them

Select one start for each required palindrome. Go around the cycle of
108 starts. The next selected start must be far enough away that the
two different palindromes agree wherever they overlap. The
[checker](word_support.py) compares all permitted suffixes and prefixes.

| Minimum gap to any different palindrome | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|
| Number of palindromes | 2 | 4 | 10 | 10 | 6 |

Those gaps sum to **142**, exceeding 108. The comparison across the last
origin uses the observed repeated contacts. No artificial continuation
enters. Discarding origins or reweighting them cannot add a missing word.

The same counting argument applies to any cyclic support shorter than
142 with the measured overlap. It excludes an exact fit to these
empirical joint frequencies. It gives no statistical rejection of a
process from a finite random sample. A different ensemble, a different
clock, an approximate fit or a measurement with its own changing memory
needs a separate test. A successful two-point forecast alone does not
license an excitation energy.

Run `python3 -IBS word_support.py` here to check the signed tours,
palindrome counts and original detector.
