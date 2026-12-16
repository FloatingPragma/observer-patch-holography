# Can two exterior receivers predict the work at BK?

**Yes on the [balanced launches](balanced_signal.md).** P and Q each need
only their first electric change. Outside that family an extra circulation
leaves both electric histories through write three unchanged while shifting
the field price at BK by **1/8748** per transfer.

[Exact records](remote_balance.json) · [Replay](remote_balance.py) ·
[Independent checks](test_remote_balance.py)

## 2a · Two signed changes

Use Level 202 r3000, shot 0, release `20261203-electric-seams-v1`,
manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The archive supplies the [contacts](../row_27/rail_match.md). These
follow-ups supply sharp stocks, compensating charges, the two integer
turn settings t,u and zero initial magnetic flux. Keep the scheduled
GA, CD, EH transfers and their reversals (d=1), or park them (d=0).
The receivers need none of the three settings as input.

Omit the prefix 159717. P reads 7765→7786 and Q reads 7412→7456.
Each subtracts its signed electric reading immediately before the first
free field write from the next one. Match local field counts including
waits separately from the material visits. Put

    A = 9ΔP + 13 = 4d − 13t + 4u
    B = 9ΔQ − 31 = 2d + 21t + 5u.

The [free step](face_balance.md) is linear. For each source choice the
origin and unit turns on the two axes fix these coefficients and the BK
predictions below. The same three checks keep the source readings on
resonance, so the sharp jumps are fixed throughout the family. Now

    4B − 5A = 149t − 12d,       21A + 13B = 149u + 110d.

The first residue modulo 149 distinguishes d. Round 9ΔP and 9ΔQ before
combining them. Absolute errors below 1/18 per increment suffice, or
below 1/36 per individual reading, including calibration. A constant
local offset cancels. Either receiver alone separates the twelve listed
trials. For general integer settings P alone misses shifts (4,13) and
Q alone misses (5,−21).

At 7784→7787 predict the final E and last increment v, then the
[field change](balanced_signal.md#why-one-more-electric-record-matters)
on transfer of the positive stock to K,

    E = t + 2(1−d),     v = u + 4(1−d)/27,     ΔH = (1−2E+v)/108.

The absolute E prediction uses the prepared field reference. All twelve
predictions agree with the [BK record](balanced_signal.json).

## A control that survives the terminal charge test

Add the 50 signed coefficients `EXTRA` to the launch turns in their
listed order at active (0,0). Each face boundary has zero divergence.
The [backward calculation](rail_flux.md) checks that all ten initial tree
readings agree. The direct replay includes two further face layers
around each incident face for three writes. In particular Q requires
extending the original source chart. The two calculations agree exactly.

P, Q and all three source contacts agree at every stop 0…3. Each
source transfer still costs zero net field energy. The two BK sequences
are (−2,−1,0,0) and (−2,−1,−1/81,0). Even initial and final isolated
material probes agree. The last increment rises by 1/81. The mean
imbalance changes by the common hop probability times 1/8748.

**One extra control.** AB at write two distinguishes these two launches
at absolute error below 1/162. More generally, with B still positive
and all its contacts counted, Gauss gives BK = 1 + AB − BC. These two
signed records at writes two and three also recover the price outside
the prepared family. This concerns a calibrated local energy change.
The result supplies no independent clock rate, physical area or gravity.

Run `python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.remote_balance`
from the repository root.
