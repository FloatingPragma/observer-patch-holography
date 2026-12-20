# Every closing meter on the unshifted histories

**2a · One delivered history at a time.** Each home can use its
delivered comparison history and the [field transfer](../../law.py)
to calculate the closing meter at each of its contacts. This
retrospective check withholds the entire close array, loop reports,
hand signs and detector settings. It uses the measured opening offers,
appointment and transfer records, and the specified port frame and
dynamics. The transfer and local inputs at the target write are given.
Thus this predicts a different observable conditioned on those inputs.
It does not forecast what every observer will choose or measure next.

[Reader](every.py) · [Results](every.json) · [Tests](test_every.py) ·
[Independent transfer](ordinary.py) · [Geometric past](CONE.md)

The ordinary controls cover 32 starts at 20 homes, eight at 80 and
four at 320. Two of the smallest starts settle without active writes.
Each contact has two homes. Count its reading once per write. The
unit here is the active write on the originating observer's recorder.
The following scores use absolute error at most $10^{-9}$.

| Homes | Active writes | Distinct closes | Independent Taylor calculation | With the law's matrix order |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 140 | 4,200 | 4,200 | 4,200 |
| 80 | 249 | 29,880 | 21,850 | 29,880 |
| 320 | 190 | 91,200 | 89,679 | 91,200 |
| Total | 579 | 125,280 | 115,729 | 125,280 |

The independent implementation uses loop products and a Taylor
matrix exponential. It first misses at write 43 on 202612903 and
reaches absolute error 0.0192 rounded up. The other losses are on
202612910, 911 and 912. Using the same matrix routines and operation
order as the simulator gives maximum error below $1.3\times10^{-14}$
on this machine. This second column of results checks that the
delivered data suffice to replay the meter with the given arithmetic.
It is sensitive to floating point implementation and makes no claim
of independent confirmation of the law or stability at long times.

## 2b · How much of the history is used?

All addresses are evaluated together by a local recurrence. The
[triangle inequality and dependency argument](CONE.md)
show which inputs can reach any chosen close. For one detector on
each history, also remove the excluded terms explicitly. Use contact
23 at 20 homes, 61 at 80, 60 at 320. The geometric restriction gives
the same prediction as the full calculation for every one of these
579 target writes. Using the law's arithmetic gives 579 hits. The
separately scored [Taylor reconstruction](CONE.md) retains its misses.
The tests repeat selected early and late targets with all excluded
openings and gains replaced by invalid numbers.

This is a sufficient past for the field response with gains supplied.
It does not constrain the mechanism producing the gains. The surface
and the relay graph still give alternative descriptions. A proof of
three independent spatial directions or of gravity needs a comparison
that distinguishes these accounts.
