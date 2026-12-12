# Where does the electric rule exclude halves?

**The released producer chooses the weak split when it reads the calibration.** On the complete Level 1 sphere its input check accepts just one of thirteen weak assignments at the same gain. In a temporary copy, checking only that the two responses add to the parent admits all thirteen. Even two halves pass every subsequent reciprocal, local balance and exchange reversal check. There is no loss of resolution at a half on this instrument.

[Design](DESIGN.md#which-operation-rejects-other-shares) · [Released check](../../../coupled/electric_run.cpp#L101-L105) · [Replay](producer.py) · [All contacts and hashes](producer.json) · [Level 202 observations](README.md)

## What the owners see

Use release `20261203-electric-seams-v1`, seed 2026120113, shot zero, [Level 1](../../../RUNS.md). The native manifest SHA-256 is `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The reader hashes the manifest, all five files used and the C++ source. Recompiling the released producer and applying its archived calibration reproduces all **640 bytes**, including missing records and route identifiers. Three double–vacancy conversions, 102 quiet contacts, 15 abstentions and 14 booked exchanges cover this preparation. The 14 bookings on this sphere are unrelated to the balanced 14-comparison panels on Level 202.

Observers 3, 11 and 66 began vacant, facing doubles at 1, 10 and 25 respectively. On all three recorded draws, the former vacancy receives stock 4. Its field change is zero on the deployed assignment. The peer retains the whole negative charge. The comparison below multiplies the common gain by four, preserving every normalized charge. This permits exact halves, quarters and thirds in the same byte format. A signed entry is a change from the preparation. Each face of a booked seam restores its opening on the inverse.

| Response on 4 and 5, parent −12 | Accepted by released check | Each former vacancy reads | Nonzero bookings of 14 | Bookings of magnitude 6 |
|---|---|---:|---:|---:|
| 0 and −12 | Yes | 0 | 11 | 0 |
| −3 and −9 | No | −3 | 12 | 2 |
| −4 and −8 | No | −4 | 12 | 0 |
| −6 and −6 | No | −6 | 10 | 2 |
| −12 and 0 | No | −12 | 11 | 0 |
| 0 and −12, colour changed from +4 to −6 | Yes | 0 | 11 | 8 |

Rows refused by the released check show **only** the temporary comparison. The other rows agree byte for byte between implementations. The last row is a different calibration run through the unchanged executable. For example 14 and 15 see +6 and −6 on exchange. A half-sized difference by itself cannot identify a parent split. Even the quarters control gives two such bookings, between 5 and 7 and between 69 and 71. On the halves control the bookings of that size are between 43 and 40 and between 46 and 47. Both products of every conversion then read −6. No simulated alternative is an observation of the released law.

## The one change and its scope

In an isolated build replace the tests $q_4=0$ and $q_5=q_6$ by $q_4+q_5=q_6$. Keep $q_0=0$, the material files, signed endpoint convention, stock draws, appointments, integer storage and all downstream arithmetic. Test $(q_4,q_5)=(-n,n-12)$ for every integer $0\le n\le12$ at the same parent and with the same three colour responses +4. Both builds refuse an unbalanced pair $(-1,-12)$.

The result extends algebraically to lossless real arithmetic. For any real $t$, assigning $u=td$, $v=(1-t)d$ preserves the sum at each formation. The two changes have opposite signs. A swap records the difference, and reversing it adds the negative difference. Summing over a cut cancels both records of every interior seam for every $t$. A free face circulation contributes zero to that cut. All these checks accept the entire family. The split changes the actual recorded field. These laws are distinguishable. The checks establish conservation, while the stronger equality selecting $t=0$ enters through the calibration.

A second reviewer computed the three formation changes, all bookings and output digests independently in Python. The digests agree for the original calibration and all six table rows above. The result explains why the [counting proof](Menu.lean) and [parent comparison](Parent.lean) can establish the unit on the tested observations while the [admission question](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) is open. An independent physical reason that rules out the other responses must apply before consulting the electric outputs. The [material comparisons](../port_reference/routing/README.md) have identical returns under changes to those responses. This exclusion concerns these tests only.

Run from RER with My Passport mounted, a C++17 compiler and CommonCrypto on macOS or OpenSSL on Linux. Only a temporary directory receives the compiled files and alternative electric records.

~~~sh
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B model/candidate_laws/reciprocal_seam/openwave/row_01/catalogue_echo/producer.py "$archive"
~~~
