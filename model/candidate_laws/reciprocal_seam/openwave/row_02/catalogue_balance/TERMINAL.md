# Which weak sign came back?

At [footprint 79044661257994](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044661257994),
observer **1553752664** records lower Z on return. Its untouched birth
partner **1553752688** reports upper Z in the same terminal comparison.
The receiver **1553752667** has the matching copy of the return bit.
Under the strict birth rule, this identifies an incoming lower weak
component and a lower return. Electron, muon, tau and a scalar with the
same internal response all give these signs.

## One comparison per preparation

The [registered reader](../../../coupled/coupled_run.cpp#L228-L289)
uses separate preparations for the raw and chart-corrected arms.
Each gives one joint draw. The two peer copies check the record and
add no independent draw. The sharp electric experiment and the
commissioned second hop are separate preparations throughout.

In [the Collider convention](https://github.com/muellerberndt/large-defect-collider/blob/e57782b0c1cd48896131f8b9a28ea536a1c3c38a/science/electric_catalogue/build.py#L330-L339)
bit 0 means lower, bit 1 upper. Reversing both labels preserves all
sign agreements. Let `a` be the returned bit and `h` the held bit.
The archive packs the pair as `a + 2h`. Each
[strict term](../../../coupled/electric_audit.py#L52-L66) has opposite
weak signs. The reference is untouched. Its Z projector commutes with
the entire booked operation on the other half. Thus conditioning on
`h` selects incoming bit `1 − h` on that copy. With U the booked weak
turn, the probability of each pair is ½ times the squared modulus of
the U entry from that input to output `a`. The unread links do not mix
the two alternatives at fixed held Z. No intervening sharp read or
coherence measurement is assumed.

The lead's [48-byte records](../../../coupled/row_schema.json) are
zero-based rows 48693617, 48693641 and 48693620 respectively. Birth
uses slots 2 and 0 at ports 0 and 3. The booking uses slots 1 and 2 at
ports 8 and 10. Source bytes 34–36 read 10, 2, 2 (Z/Z, raw, corrected).
The partner's bytes 45–46 read 2, 3. The receiver's byte 39 reads 16.
These are terminal comparisons after return. No elapsed time enters.

## Why the detector sometimes gives an exact return

[Trial 75](../../../coupled/table-contract.json) applies positive
turns at ports 4 and 7. Their [weak frame vectors](../../../../../experiments/joined_seam/current_epoch.py#L33-L48)
are opposites. Thus their weak projectors are Q and I − Q. The
[two turns](../../../coupled/make_tables.py#L19-L31) multiply to
exp(−iπ/6) I. Conjugating by the receiver chart leaves this scalar
unchanged. Hence corrected Z/Z must give opposite bits with probability
one in exact arithmetic, also for any other antipodal pair and for
idle. A single equal pair would contradict that implication on those
settings. Z/Z cannot measure the scalar phase. Inserting a swap of
the two returned Z levels makes the bits equal, even with consistent
copies. [The controls](test_terminal.py) distinguish this change in
the expected signs from broken copies and altered input bytes.

The [three catalogue windows](https://github.com/muellerberndt/large-defect-collider/blob/e57782b0c1cd48896131f8b9a28ea536a1c3c38a/science/electric_catalogue/weak_two_hop.py#L267-L294)
contain 3,146 delivery records. Of 1,020 active Z settings, 374
have held Z. Use all 374, independent of either sign or the receiver's
load. These are historical simulated draws at seed 2026120202.
The comparison is exploratory. Counts describe these windows only.

| Booking | Pairs | Equal bits, raw | Equal bits, corrected |
| --- | ---: | ---: | ---: |
| Idle | 4 | 2 | 0 |
| Antipodal ports | 34 | 11 | 0 |
| Other pulses | 336 | 116 | 28 |

The corrected arms give 194 incoming lower tags, of which 177
return lower. Eleven of 180 incoming upper tags return lower.
The raw arm omits the inverse chart. Both arms can resolve a change
of sign. The exact return depends on the supplied pulse and correction.

Among the five bookings at chart 30, trial 75, four give incoming and
returned lower. Two sources began vacant and two began double. In the
[declared charge table](../../../SPEC.md#electric-seams), the source
change at birth would be −3 thirds for the former vacancies and zero
for the former doubles. These are conditional predictions for an
unread link. Squaring that change assigns two numbers to the same
weak tag. The surroundings differ, and no common rest energy follows.
The [energy ambiguity](../native_mass_identifiability/README.md)
also leaves the Z/Z probabilities invariant. This test supplies
neither a species discriminator nor an energy for the 511 keV anchor.

## Reproduce

Use Python 3.11+ with SQLite deserialization, SymPy, NumPy and
cryptography. Run here. The first command checks the [stored tuples](terminal.json)
offline. The second compares the signed archive with the complete
receipt. Pass `--archive DIR` for a different observations root.
`--emit` prints regenerated JSON to stdout.

```sh
python3 -B test_terminal.py
python3 -B terminal.py --verify
```

The [reader](terminal.py) verifies the Ed25519 discovery record of
[release 20261203-electric-seams-v1](../../../RUNS.md#local-data-and-collider),
run `level202-r7904`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
It checks the catalogue and both digests of windows 0, 223 and 447.
It independently decodes three material rows per booking, checks the
reciprocal gateways and compares all 1,122 observers with the signed
deliveries. It imports the law's exact frame construction and uses
the calibrated trial menu. It does not regenerate the native draws.

The native comparison reads 21 blocks of 32,768 owners from six files.
The range pin uses the [Collider block index](https://github.com/muellerberndt/large-defect-collider/blob/e57782b0c1cd48896131f8b9a28ea536a1c3c38a/docs/LSS/data/observer-directory/index.json)
(SHA-256 `3ab5fb46dfc9789fe5cb77fadcd2ad258faf16f4cf510b4e75f7800f4ae9600e`).
For each name in sorted `FORMATS` order and block in ascending receipt
order, hash the concatenated ASCII lines
`name block blocks[name][block]\n` with one space between fields.
The reader replaces the last field with the digest of the actual
bytes. Unread blocks lie outside this check.
