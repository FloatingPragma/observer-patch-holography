# Can a listener distinguish the two transfers?

**2a · Yes, one local write later.** For [home 4 on L2-6093](POLARITY.md)
the three loop reports have identical laws in two different histories.
Both homes 6 and 75 would trigger in the alternative. Both are silent
in the delivery. Either flag separates this pair. Other histories can
still agree on all six flags. These records test Unison Loom.
The final law has not been found.

[Reader](polarity_hands.py) · [Checks](test_polarity_hands.py)
· [Repeated source comparison](REPEATED_SOURCE.md)

## 1 · What is disclosed?

Use the same [eight deliveries](POLARITY.md#1--two-legal-histories-through-the-comparison)
and preparation. Receivers 0 and 79 or 0 and 319 compare the complete
active records. Replay the information available to listener h with
the initial settings supplied retrospectively.

* Start with the calibrated opening loads at write 2. At local write
  3 keep the write 2 comparison signs and contact tuples at h and its
  immediate neighbours. Use the [same consent condition](polarity_region.py)
  as for the three loops. The retained tuples and separated loads
  must guarantee another opening for every competing assignment.
* At local write 4 h has the write 2 records from two contacts away.
  First disclose only whether each of those six homes changed load
  in **any** of its three slots. This is the trigger for a hand
  measurement. The value of that measurement stays hidden.
* For comparison, give the listener the exact three circulations from
  later imports. These contain more information than the noisy loop
  readings. Use them only in the two columns that name them.

Count all legal hidden comparison words by the [ordered pass](polarity_region.py).
Keep the backward dependencies of every incident ring and all slots
at the six homes. An unexposed sign with equal outcomes counts twice.
After the last relevant slot of a home, discard its load. Sum the integer
weights by trigger mask and vector J of signed gains on the union of
the three rings. Summing over masks recovers the earlier distribution
up to a common factor from the extra signs. The checks compare those
counts and replay both complete passes of the home 4 example.

## 2a · How much remains uncertain?

For each listener count whether the realized disclosures still allow
several J. Separately average the sum of conditional variances of the
coordinates of J divided by 12 over **all** possible disclosures.
Sum this spread over listeners, counting a shared seam once per
listener. It measures uncertainty in that reader, without giving an
extensive energy for the sphere.

| Level and reading | Initial | Six flags | Exact circulations | Both |
| --- | ---: | ---: | ---: | ---: |
| 1, ambiguous out of 129 | 117 | 80 | 8 | 1 |
| 1, expected spread | 3.7214 | 2.0082 | 0.1646 | 0.0267 |
| 2, ambiguous out of 1,035 | 942 | 622 | 136 | 14 |
| 2, expected spread | 31.5635 | 15.4523 | 1.9869 | 0.4865 |

Keep the 191 level 1 and 245 level 2 listeners outside the consent
test unclassified. Home 68 on L2-9093 still has two alternatives
after **both** disclosures.

## 2a · Predict the remaining contacts without the circulations

After seeing the mask, enumerate subsets of ring coordinates in
order of increasing size. Take the first set whose projection is
one-to-one on the surviving vectors. Freeze that set, read only those
signed gains and predict every other gain. A failed prediction or
a missing vector would reject the reconstruction. This minimizes
the number of additional fixed coordinate queries for each mask.
It makes no claim about adaptive codes or faster delivery.

| Level | No query | One | Two | Three | Four | Wrong vectors |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 49 | 47 | 23 | 7 | 3 | 0 |
| 2 | 413 | 389 | 178 | 49 | 6 | 0 |

Home 4 has 36 possible vectors, two with the recorded flags
and three with the recorded circulations. After the flags, the
zero reply on seam 193 identifies all 14 coordinates. This tests
a compression of delivered records. The signs in those records
were already available before decoding.

## 2a · Does a separate electric meter see this difference?

Let m be the initial conditional mean, a the change of mean after
the six flags. Sum \(a\cdot(J-m)/12\) over listeners. Substitute the
[electric estimate](polarity.py) for J using the two adjacent pairs
of closing and opening meters and the measured force. Combine all
weights on a seam into W before computing the conditional variance
\(3\|W\|^2+(39/225)\|W B\|^2\), with B in the normalization of
[the delivered meters](latency.py). Add variances across bookings.
This conditions on the transfer histories and uses the independent
meter noise in the Loom calibration.

| Level | Signed gains | Electric reading | One standard error |
| --- | ---: | ---: | ---: |
| 1 | 1.734 | 3.402 | 0.864 |
| 2 | 15.922 | 14.465 | 2.901 |

This comparison supports a contribution from the transfers. It
leaves the absolute rest energy and the calibration to elapsed
time open. Run `python -B -m model.candidate_laws.unison_loom.polarity_hands`.
