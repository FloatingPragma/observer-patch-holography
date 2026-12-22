# Can home 10 see a returning double?

**Yes, with a different choice at odd contacts.** From an actual Arc
opening, the chance that home 10 reads a double after each of ten
successive eight-write intervals is about \(3.14\times10^{-25}\)
with the native law. It exceeds 0.99 in the comparison below. A stop
before the last appointment counts as a failure. The [native damping
bound](../../../CHARGE_MODES.md) and this control both concern the
unnormalized probability of a report at a given write. Unison Spindle
is the reference law. The final law has not been found.

[Calculation](charge_orbit.py) · [Independent replay](../../../test_charge_modes.py)
· [Archive check](charge_choice.py) · [Home record](../../records/1801/home.json)

## 1 · Keep the prefix, change one decision

On the unforced complete L0-1801 settlement, receivers 0 and 19 agree
on the third opening. The double is at 10 and the vacancies are at 8
and 18. The active digest is
`2406381d9cabc6df1cd8b1131fbb31bd33b1739de03bf15c469f95c3de0eabeb`.
The bundled home journal has the same SHA-256 as this archive copy,
`f338ccfffea1e3b22d52d1cccec8b4263b74f0ecb23b4296a4489edc36c77017`.
In the recorded continuation the double opens at 15, 15 and 6.
It disappears in the sixth write. The following probabilities use
the third opening and the orders of partners. They are calculated
continuations. The delivered later readings stay unchanged.

Keep the Gaussian errors and the common field. At an odd contact
with loads x and y, swap when

\[
 \Phi((y-x)(\mathrm{lo}-\mathrm{hi})\sqrt{s}/2)>1-p .
\]

Here s is the combined precision and \(\Phi\) is the standard normal
distribution function. The argument is standard normal conditionally
on the records before this choice. Exchanging the endpoints leaves
the test unchanged. At \(p=1/2\) it gives the original comparison.
Use \(p=1-2^{-16}\) to test whether a small probability of holding
still permits a long oscillation. The same words, stop, ports and
partner order remain available. This deliberately extreme probability
is already incompatible with the measured swap fraction. The exercise
checks the resolving power of the argument.

## 2a · What should the observer look for?

First let every eligible contact exchange. Each row gives the load
addresses before a complete write. Count an exchange of unlike
loads with odd sum once. Two vacancies can meet without a choice.

| Double | Vacancies | Choices |
| ---: | --- | ---: |
| 10 | 8, 18 | 9 |
| 15 | 10, 14 | 5 |
| 1 | 13, 15 | 9 |
| 9 | 1, 8 | 8 |
| 18 | 9, 10 | 8 |
| 14 | 15, 18 | 10 |
| 13 | 1, 14 | 7 |
| 8 | 9, 13 | 8 |

The next row repeats the first. For the changed probability the
chance of following all ten cycles is at least \(p^{640}>0.99028\).
Other paths may give the same reports.

To include every path under the native rule, use integer weights on
the \(20\binom{19}2=3420\) possible triples. Start with one at the
recorded opening. At each contact add the weight of the swapped
triple to the current weight, doubling if the loads agree. Set the
weight to zero if the double and a vacancy meet. The common
denominator doubles at each of the 30 contacts. Every eighth write
discard triples with the double away from 10. The retained probability
is 0.00432682 after one check and \(3.13821\times10^{-25}\) after
ten. A second calculation moves the twenty loads in ballot order
and tests both probabilities.

## 2a · Does this report contain a long-lived mode?

In the all-swap limit the transfer F on triples is a partial
permutation. The order permutes home names until an opposite pair
meets. On surviving assignments it is injective, including the
unordered pair of vacancies. Enumeration gives three cycles of
length eight, one of length twelve and 3,384 other starts, all
lost within fifteen writes. The independent replay checks all
3,420 assignments.

Let \(u\) concentrate on the third opening and let \(v\) indicate a
double at 10. The sequence \(v^T F^n u\) is one every eighth write
starting at zero, zero elsewhere. Thus \(v^T(zI-F)^{-1}u\) has
residue \(1/8\) at \(\zeta=e^{i\pi/4}\).

On the circle of radius \(1/64\) around \(\zeta\) the induced
one-norm of the resolvent is at most 80. The disjoint blocks give
a maximum. A chain costs at most \(15(64/63)^{15}<20\) by the
finite geometric series. Each cycle Fourier projector has one-norm
one. The other eighth roots are more than 0.7 from the circle,
giving \(64+7/0.7\). The twelfth roots are at least
\(2\sin(\pi/24)-1/64>0.24\) away, giving at most \(12/0.24\).

For the changed transfer K the order has eight disjoint layers
in sequence. At most three odd decisions occur in each layer
before loss. Couple each column to F through the first hold.
Then \(\|K-F\|_1\le 2\cdot24/65536=\epsilon\), counting loss too.
Since \(80\epsilon<1\), the Neumann series and resolvent identity
bound the change of the scalar contour integral divided by \(2\pi i\)
by

\[
 \|v\|_\infty\|u\|_1\,\frac{80^2\epsilon}{64(1-80\epsilon)}
 <1/8 .
\]

Hence a pole remains inside the circle in the actual home 10
response. Its modulus exceeds \(63/64\) and its angle exceeds
\(\pi/4-\arcsin(1/64)\). In 42 writes the mode turns more than
five times and retains over half its amplitude.

## 2b · Does the cycle measure time?

The changed comparator still cancels the common field and eventually
loses the double almost surely. Receivers 0 and 19 can count a return
by their agreement on home 10's word. A fast circuit and a slow one
can give that same report. It supplies neither a clock calibration
nor evidence for a stable particle.
