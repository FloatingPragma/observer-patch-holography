# An arrival with two possible origins

**Two neighbours can tell with certainty that a single was added upstream.
They cannot tell which of two stations added it or whether it was charged.**
One report from the first contact identifies the launch station. The charge
can still be read at that station. The last station receives a new product
of its own contact.

This exploratory calculation uses the five-owner path in the
[Level 202 receipt](../../../particles/standard_model/charged_lepton_comparison/defect_histories/readings.json)
of release `20261203-electric-seams-v1`. Its two camera checks use
manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`
at radius 3,000 and `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`
at radius 7,904. They overlap. We calculated exact outcome probabilities
from the deposited path, without drawing new trials. The example was
already known to transmit a load difference over four contacts.
[Design, prior knowledge and sources](DESIGN.md) · [Joint records](receipt.json)

## What each station knows

The five stations in path order are 1569393264, 1569393220,
1569393544, 1569393547 and 1569393545. Call them A, B, C, D and E.
They start with loads 0, 2, 0, 2, 0 on the unchanged preparation.
On a fresh copy put an upper (neutral) or lower (negative) single at
either A or C. Hold the other contacts quiet. The four registered
primary comparisons are AB, BC, CD and DE at service ranks 9, 35,
36 and 37. Each shared station's receipts fix the order. The test uses
no elapsed duration. No one books a transport or reads the other arm.

D compares the loads entering CD and DE and its signed electric changes.
E compares its own copy of DE with D's, including the opposite change.
They also share their settled loads and charges. No catalogue, launch
flag or absolute background comes with these records. Their readout
uses electric changes from each seam's own preparation reference.
The table marginalizes the private coin. Both coin values have equal
weight and the same readings for each listed outcome.

| Opening | D sees at CD | D and E see at DE | E's final load | E's final charge | Probability |
| --- | --- | --- | ---: | ---: | ---: |
| Unchanged | 0,2 strict | 1,0 quiet | 0 | 0 | 1 |
| Single at A or C, either tag | 1,2 quiet | 2,0 strict | 1 | 0 | 1/2 |
| Single at A or C, either tag | 1,2 quiet | 2,0 strict | 1 | −e | 1/2 |

On either launch D records no change at CD. At DE the changes
in thirds of e are (0,0) or (+3,−3) respectively. D always finishes
with one load and the complementary charge. The unchanged row combines
the two CD outcomes, both kept in the receipt.

**Why the complete downstream distributions agree.** After AB and BC,
C has one load in both launch preparations. For a launch at A, BC made
a fresh pair. For a launch at C, AB made the pair and C retained its own
single. The CD contact restores the stocks in either case. D still has
its original double, a one-dimensional stock sector. The last service
receives that double, a vacancy and its own untouched seam. Its output
law is fixed regardless of which upstream single touched D. The original
tag stays at its own address by quiet restoration. The proof concerns
completed services with no other path feeding the receiver. In particular
it cannot be transferred to an experiment that also propagates a field
from the launcher.

The total variation distance of the two receivers' joint distributions
is one for any upstream launch against the unchanged opening and zero
between any two upstream launches. For equally frequent independent
choices of origin and tag, even the best decoder therefore gets the
joint answer right only one time in four. A perfect charge read at E
still leaves the launch charge unknown. A separate direct preparation
at E gives two disjoint charge readings and verifies sensitivity.

## One extra report locates the origin

B's first contact was quiet for a launch at A and strict for a launch
at C. Once E reports a single, this one bit resolves the remaining
origin ambiguity. No additional copies of the downstream observations
can do that. Asking the identified launcher for its own retained charge
also resolves the tag. This is an exchange of records after the test.
The last product by itself has neither distinction.

The first-contact rule extends to any isolated alternating path of
2m+1 owners, with vacancies at even indices, doubles at odd indices
and one single inserted at index 2j. Process contacts left to right.
Before the insertion each double pairs with the vacancy on its left.
From the insertion onward a single is on the left of each double,
so each pairs with its right vacancy and leaves the next left neighbour
single. Induction fixes the first strict flags at doubles numbered
0 through m−1 to **one exactly for indices below j**. Thus k fixed
reporters give k+1 distinguishable intervals of j. Every one of the m
flags is needed to resolve all m+1 placements using this restricted
menu. This bound concerns fixed subsets of these flags. The script
checks every subset through nine owners. Longer paths here are a
finite theorem family without a claim of longer observed travel.

## The changed rule gives a false arrival

We exchanged the stocks at each quiet contact containing exactly one
single and changed the signed electric record accordingly. The very
same reader now returns the launch charge with certainty for both
origins. **It also reports a single on every unchanged preparation.**
The first strict write on AB supplies a single which the changed
rule passes along. This failed sham check stops the comparison from
counting as a clean detector of a travelling particle.

The [follow-up question](EXTENSION.md) tested all twelve homogeneous
rules that keep equal loads fixed, choose keep or swap separately for
01 and 12, and choose keep, swap or the original strict write for 02.
The flags below refer to the final load and charge at E.

| Rule | Detect a single from A and C | Reject the unchanged opening | Separate the two tags from each origin |
| --- | --- | --- | --- |
| Registered primary | Yes | Yes | No |
| Exchange both mixed pairs, keep the strict write | Yes | No | Yes |
| Exchange both mixed pairs, keep or swap 02 | A only | Yes | A only |

The receipt gives all twelve rows. Only the registered primary rule
passes both presence tests. Only the mixed exchange with strict writes
separates tags from both sites. A direct proof explains the obstruction.
For A's tag to reach E, a single must first pass B's double and then
C's vacancy. If it stays at either encounter it has no later contact.
Both mixed exchanges are therefore necessary. If AB keeps or swaps 02
on a launch at C, B holds a double or vacancy and the BC exchange
takes C's single back to B. If AB instead writes two singles, it
does the same on the unchanged opening and the B single travels all
the way to E. These cases exhaust the class. Alternative rules are
controls, with no change of candidate or proposal to adopt one.

## Scope and replay

For **04**, one localized load difference persists between paired
histories. Its origin can be reconstructed by comparing reports. The
same charged excitation in free evolution remains to be identified.
For **02** two recoil readings at different sites cannot be assigned
to one stock from these arrival data. For **09** a neutral arrival can
follow a charged launch and gives no bound on its mass. For **30** the
path carries a presence signal with no phase or calibrated wavelength
measurement. These results change no grade or filing gate.

From this directory, with Python 3.10 or later, run

```sh
python3 -B check.py
python3 -B -m unittest -v test_identity
```

The standalone enumeration uses the standard library. It checks the
source digests, reciprocal copies, original electric branch, three
deposited load traces and sharp endpoint probabilities. It recomputes
the receipt and fails on a difference. The first creation option
`--create` refuses an existing file. The tests also reject a decoder
that leaks B's report and a substituted control. To compare the
independent sharp generator with all 49 registered ordered columns and
the booked exchange control, run from the repository root

```sh
.venv/bin/python -B model/candidate_laws/reciprocal_seam/openwave/experiments/free_matter_identity/check.py --native
```

This additional check imports the candidate's `electric` module and its
strict write. Squared amplitudes are sufficient for the stated sharp
records because the two branches differ in the final charges and
the coin outcomes are orthogonal. There is no interference or waiting
instrument in this protocol.
