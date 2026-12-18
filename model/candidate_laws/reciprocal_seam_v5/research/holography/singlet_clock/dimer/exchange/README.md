# Can the holders see exchange interference?

**2a · Yes with a supplied detector.** The holders ask whether
two negative charges and two vacancies stay paired at each
comparison. They then read the four final seats. For the shorter
junction on the deposited fields they record 10 hits in 262,144
simulated launches. Reversing the relative sign of exchanged
routes at fixed dynamics predicts about 704. Both junctions
separate these signs on both electric preparations.

The release gives the ordinary sum of route amplitudes. The
test excludes an extra minus for exchanging these two sharp
pairs with all other phases fixed. It cannot establish the
statistics of a freely propagating species. Removing the
detector loses the evidence for intact pairs.

[Plan](PLAN.md) · [Junctions](junction.py) · [Calculation](release.py)
· [Counts](records.json) · [Reader](detector.py) · [Checks](test_exchange.py)
· [Clock question](CLOCKS.md)

## Which holders take part?

Use the [Level 202 opening and Collider](../../passage/README.md#who-compares-which-records)
with manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The archive supplies the contacts, priorities and deposited
links. The launches and returns are simulated continuations
from the [Collider columns](../columns.json). Add 1,597,150,000
to each address. Start with home 785 and number seats from zero
in the following order.

| Seats | Centre | First arm | Second arm | Third arm |
|---|---|---|---|---|
| 7 | 785 | 787 784 | 796 790 | 1106 1118 |
| 10 | 785 | 787 784 22096 | 796 790 1113 | 1106 1118 1119 |

Of 64 and 144 ordered junctions, 18 and 57 have independent
tip directions from the centre in all 28 World displays. Use
the first in address order for each length. This rank test
allows coincident interior positions in a display. It proves
neither three physical distances nor motion in a continuum.

On each of the first two arms place a negative at the penultimate
seat and leave the tip vacant. Give all other homes neutral
singles. Keep the sealed order on the arms and hold exterior
contacts. Orient the links outwards. The deposited field is
three on the last link of the second arm on seven seats and on
the last two links of that arm on ten seats. All others start
at zero. Repeat with zero throughout at launch. In both cases
the electric price stays on. For a cut with $N$ negatives on the
outer side the link is $f+3(N-N_{\rm launch})$, since only a
crossing of the cut changes it. Inactive links pay their price
at every matching.

## How can the holders tell which partners moved?

Ask a single joint yes or no after each complete matching.
A yes requires disjoint paths of at most two contacts from
negatives to vacancies. On ten seats leave at least one seat
between the paths. Supply an ideal coherent projection that
preserves superpositions within yes. Stop on no. The holders
compare the records from release, counting waits. At the final
count a hit requires the following charge and load replies.

| Seats | Count | Negative | Vacant | First possible interference |
|---|---:|---|---|---:|
| 7 | 17 | 4, 6 | 3, 5 | 12 |
| 10 | 30 | 4, 9 | 5, 8 | 20 |

The endpoints and counts come from a scan of deposited-field
probabilities. The guard, the counts and the sharp inputs are
supplied. Two [separate clocks](CLOCKS.md) recover these
counts on matched copies without the field key. There is
no claim of natural incidence.

There are 72 yes placements out of 210 and 168 out of 1,260.
For each placement test both assignments of vacancies. At
most one passes. For each yes and each of the three matchings
enumerate all subsets of swaps on unequal replies. Swapping
equal replies gives the same word and contributes no hop.
Among transitions ending in yes, every one of the 552 and
1,396 transitions including stays carries the two pairs to the
unique final assignment. This finite check allows induction
along every accepted route. It does not resolve intermediate
motion inside a matching.

Order the pairs by their negative seats. For each step keep
the order or reverse it according to where those charges go.
Multiplying the step signs counts whether the final order is
reversed. Changing the ordering convention multiplies the
route sign by the two endpoint signs. Thus the relative sign
between routes with common endpoints is independent of that
choice. Following the sets reachable in the two orders from
launch gives the first overlaps in the table. Prior to these
counts no final placement can show an exchange contrast.

## What changes the counts?

Let $A$ and $B$ sum the amplitudes in the two orders for one
final placement. The release gives $|A+B|^2$. A comparison
with an extra minus gives $|A-B|^2$. Destructive interference
alone says nothing about a minus sign. The phases already
present in $A,B$ matter.

For the comparison multiply a hop of a negative past the
other in seat order by $-1$. The inverse hop has the same
sign. The signed swap is an involution. Disjoint hops commute
since both orders give the same transported permutation.
In a two-word block this changes the signs of both off-diagonal
entries by conjugation and leaves the price and the two
one-contact probabilities fixed. This is a comparison rule
that can depend on a distant seat. The v5 release is unchanged.
Sorting on vacancies gives the same probabilities through the
guard. The [independent calculation](test_exchange.py) carries
a tag on either one negative or one vacancy on two copies of
the word space. It exponentiates each whole matching generator
and checks both sums and differences at every count. The tag
never enters the detector.

As a control let a supplied coherent bit retain only the
parity of the route. Tracing it out gives $|A|^2+|B|^2$.
Copying the full placement at every comparison instead removes
all route interference. Both signs then give identical counts.

| Seats | Field | Release hits | Reversed hits | Parity retained | Full copy | Free hits |
|---|---|---:|---:|---:|---:|---:|
| 7 | Deposit | 10 | 682 | 342 | 42 | 2,368 |
| 7 | Zero | 37 | 686 | 367 | 37 | 1,768 |
| 10 | Deposit | 133 | 568 | 376 | 22 | 6,303,344 |
| 10 | Zero | 78 | 146 | 104 | 22 | 2,734,825 |

Each column uses fresh grouped multinomial draws from the
calculated rates. Use $2^{18}$ copies on seven seats and
$2^{34}$ on ten. The saved triples count hits, other survivors
and failures. No rate divides by survivors. Use exact binomial
intervals for each hit rate and survival rate with tail area
$.01/80$ per side. The union bound gives at least 99% joint
sampling coverage for the 40 marginals. Widen by $10^{-11}$
for numerical comparisons including rounding to 14 places.
The allowance is checked numerically against the generator.

The deposit hit intervals for the release are
$[.00000861,.00010461]$ and $[5.51,10.53]\,10^{-9}$ rounded
outwards. The opposite sign predicts .00268443 and
$33.33\,10^{-9}$. The release and reversed banks each
exclude the other sign in all four cases. On ten seats at
zero initial field both banks admit the parity control, and
its bank admits both signs. The conclusion compares specified
models on simulated draws. Other dynamical phases can change
this inference.

## What if the detector is absent?

Only 9.63% and 0.233% of launches survive the guard on the
deposited fields. In free release with just a final question,
32.69% and 11.76% admit a pairing at that stop. Even these
final pairs need not have travelled together. On seven seats
the free hit probability is .008622. A reversal based on
negatives gives .001317 and one based on vacancies gives
.002316. The two conventions cease to agree because the free
release allows breakups. A free species assignment needs a
way to establish persistence independently of this guard.

With the [module prefix and Collider](../README.md#reproduce)
run

```sh
python -m "$m.guides"
python -m "$m.exchange.release"
python -m "$m.exchange.detector"
```
