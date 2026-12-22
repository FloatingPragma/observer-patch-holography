# Two windows on six fresh L1 openings

**2a and 2b · Observer 8 and comparisons after delivery.** At
$10^{-10}$ and $10^{-12}$ all six openings give the two
[planned windows](PLAN.md). Four give the stronger positive
reading at time 7. Opening 917 ends before that sample. On 918
another changed transfer can reach the detector on 7. Both still
have clean silence through 6. At $10^{-8}$ none gives the planned
positive first hit on 43→11 at time 5.

[Results](repeat.json) · [Reader](repeat.py) · [Tests](test_repeat.py) ·
[Opening receipts](opening.json.gz) · [Late receipts](late.json.gz) ·
[Home-addressed receipts](addressed.json.gz)

## What was measured

Each coupling uses 94 complete settlements, six ordinary controls,
36 opening shifts and 52 exchanges selected from control visits and
load words. The common stream gives 2,504 active writes. Reassigning
the hand draws [by home](MATCH_PLAN.md) gives 2,649. The six ordinary
controls reproduce exactly. These are paired checks on the same six
openings. No fresh-law run was needed for the reader.

Time 0 is the first loop reading, with $\pi/(6\ln3)$ per origin
period under the proposed clock identification. Each comparison
uses the maximum absolute change in the four matched loop channels.
Observer 8 reads loop 12 on its own face. Other readings use the
delivered journals. The near, middle and far angles are
$U=72^\circ$, $B=108^\circ$ and $C=\pi-\arctan(2)/2$ respectively.
See [the earlier comparison](FURTHER.md) for the full incidence
test. All 52 exchanges per coupling change only the selected gain
at their write, followed by exactly two changed endpoint loops.

On 43, both signs reach 12 at 2 and 11 at 5 on every start at the
two finer thresholds. The additional 43→13 comparison at B gives
time 3 on all six. Vertex 11 is unchanged through 4. At the
coarsest threshold, 13 gives time 3 on 913–915 and 4 on 916–918.
Vertex 11 is late in ten cases and censored on both signs of 917.
Control 10→12 at C has the same hit counts as 43→11. On 20→27
at U all twelve hit at all thresholds. On 20→18 at C the counts
are 10, 12 and 2 in threshold order $10^{-10},10^{-12},10^{-8}$.

| Later detector test | Candidates | Eligible, stream | Eligible, by home |
| --- | ---: | ---: | ---: |
| U at 4 | 78 | 72 | 72 |
| C through 6, silent | 42 | 31 | 39 |
| C at 7 | 42 | 14 | 17 |
| B at 6 | 82 | 67 | 75 |

Every eligible later detector meets its test at all three thresholds.
At C on 7, 27 and 21 candidates respectively face competing inputs,
and 1 and 4 more are short. All other exclusions in this table
are competing inputs. The two C rows use the same candidates.

## First eligible comparisons

The entries give exchange and receiver addresses, in ascending
order. A write-two triple lists the exchange followed by U and C.
A write-three pair lists the exchange followed by B. Each shown
comparison meets the planned timings at the two finer thresholds.
The final column is common to both couplings.

| Seed suffix | Stream, through 6 | Stream, strict | By home, through 6 | By home, strict | B |
| --- | --- | --- | --- | --- | --- |
| 913 | 0,33,3 | 0,33,3 | 0,33,3 | 0,33,3 | 53,17 |
| 914 | 3,25,3 | 21,23,7 | 3,25,3 | 3,25,3 | 2,23 |
| 915 | 16,25,0 | 16,25,0 | 9,28,2 | 9,28,2 | 17,18 |
| 916 | 12,28,1 | 12,28,1 | 12,28,1 | 12,28,1 | 64,23 |
| 917 | 3,25,29 | — | 3,25,3 | — | 22,15 |
| 918 | 9,28,2 | — | 9,28,2 | — | 1,22 |

## Why the hand coupling matters

On 917, swapping 55 or 71 on write three changes home 49's sign
from − to + under the common stream. Both change the gain at 12 on
write four. The apparent responses on 55→23 and 71→2 at time 4
fail isolation. With draws matched by home, 49 stays negative,
the gain at 12 stays fixed and the two responses first appear at 6.
Across the 88 intervention arms the couplings give different hand
reports in 56, changed gains in 48 and changed loop records in 48
on their common prefixes. Stopping writes differ in 39.

The result constrains the stipulated direct travel interpretation.
An angular relay can also produce these timings. An absence through
a deadline counts as a travel bound only under prompt visibility.

Run from the repository root. In the output, each candidate array
lists vertex, earliest competing time within the matched trace,
first raw change, then first change at each threshold. A negative
time means no detected change. A null competitor means none in
the observed window.

~~~sh
python -B -m model.candidate_laws.unison_latch.light.windows.repeat
python -B -m pytest -q model/candidate_laws/unison_latch/light/windows/test_repeat.py
~~~
