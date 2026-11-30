# Recover a native comparison from the other observer's tape

Recovering a withheld working word requires the correct observer, reciprocal address and appointment. The level-202 wide archive stores both endpoints of 576 gateways across 48 sweeps. For each appointment, withhold one endpoint's word and read its counterpart. All **27,648 eight-bit comparisons** are recovered exactly. Reading the preceding appointment on the same gateway matches only **384 of 27,072** times. The surveyed archive has 75 exterior gateway endpoints without their partner, giving **3,600** records outside this recovery aperture. [Design](DESIGN.md) · [Source hashes, raw excerpts and recoveries](records.json.gz)

The level-13 USB archive uses a different record format. Both ends of 300 sampled gateways agree on the four comparison bits at each of two sweeps. The four observer-local detector bits differ across the two ends on **214** and **252** gateways, respectively. Recovering the comparison word therefore leaves those local meter readings to their own observers. The sampled cells include the native lender controls and fixed addresses across the sphere. [Level-13 archive format](../../../../../../experiments/mamenas_visser_formation/reader.py)

On the level-202 archive, **25,753** of the matched words would have multiple compatible bit patterns if both copies were withheld and only their full negative counts supplied. For a demonstrated shared word, the retained peer copy can control a reversible XOR that blanks the other working register and leaves the original word in the peer. A degenerate implementation of that operation can clear the working register at zero work. The observed native archive identifies the remaining record and does not specify that physical reset mechanism. [Finite recovery and continuation identities](RecordCustody.lean) · [Separate export and thermal erasure models](../controller_word_refresh/README.md)

## Can later detector records reconstruct a missing internal word?

The one-hop centre replay reproduces **4,224 comparison bits and 384 detector bits** over four sweeps from the archived schedules and preparations. The centre's longer archive agrees with the wide archive through sweep 48. On internal seam 27 at the first centre sweep, the native word is 228, with four negatives. Two calibrated control draws replace it by 225 with the same count and by 229 with five negatives. Four and five produce the same saturated turn. All other recorded banks and every detector bit in each replay agree exactly with the original. These are controlled draws at one known comparison, using the same subsequent draws. A passive downstream history on this construction cannot select which of those three input words occurred once the original internal record is withheld.

These observations settle the retained-copy premise for the enrolled reciprocal words and a concrete non-recovery case for a private internal word. The native physical refresh work, heat reservoir and independently measured proper strain remain open for OW-26.

From the repository root:

```sh
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.gravity_geometry.row26_stationarity.controller_record_custody
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/gravity_geometry/row26_stationarity/controller_record_custody/RecordCustody.lean)
```

The optional `--archive PATH` argument verifies the sparse excerpts directly against the full native My Passport level-13 data.
