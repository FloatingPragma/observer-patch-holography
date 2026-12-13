# When the charge stays put but the load can move

[Class bounds](contact_coverage.md) · [Paired histograms and hashes](contact_refine.json) · [Scan and lookup](contact_refine.py) · [Controls](test_contact_refine.py)

Quiet entry **2** in the Collider gives a simple example. At native offsets
1358954496 and 1358954499 the two homes both report zero charge. Their
settled loads are 0 and 1. On fresh copies of these records the observers
could tell whether the occupied place had changed by reading the loads
alone. In quiet entry **1**, both loads are zero. That control cannot
produce a change on the same isolated contact.

The table counts eligible **paired comparisons** on the [Level 202 cut](../slice202/README.md)
at radius 13,952. Each uses only settled load and charge to choose and
distinguish the two sharp arrangements.

| Directory records | Total | Charge contrast | Additional load contrast | Eligible |
| --- | ---: | ---: | ---: | ---: |
| Strict | 12,501,370 | 12,501,370 | 0 | 12,501,370 |
| Quiet | 372,440,984 | 188,708,265 | 14,376,321 | 203,084,586 |
| Distinct strict and quiet links | 384,942,354 | 201,209,635 | 14,376,321 | 215,585,956 |
| Bookings on those links | 52,699,118 | 28,664,971 | 1,275,624 | 29,940,595 |

The bookings overlap the primary groups. The 53,038,830 abstentions lack
mutual enrollment. For 62,787 boundary slots only one home lies in the core.
Neither group enters this comparison. All 25 directory keys have a receipt.
Quiet status concerns the primary service. Eligibility supplies a separate
experiment on one link at a time. These counts say nothing about how many
independent particles formed or how often a later exchange was observed.

## What a pair could measure

V, C, U, L and D denote readings (load, charge in thirds) of (0,0), (1,1),
(1,0), (1,−3) and (2,−3). C combines all three colours. Use the same sharp
preparation, fixed exterior or divergence residual, isolation and calibrated
matched counts as in the [single-contact comparison](contact_coverage.md).
The two homes need not deliver their later records to observer 0. No new
clock readings are added to a sealed journal.

For UV and VU both arrangements have identical electric readings. The electric
term contributes a common phase. The registered exchange sign splits the two
stationary lines by 2g, with g = π/4. A sharp load has equal weight on each.
A change of load has probability sin²(ng), which gives **1/2 at the first
count and 1 at the second**, on separate copies with no intermediate readout.
The sharp mean lies π/4 radians per continuing count above the lower line
for every fixed field. The generator convention and calibrated rate select
the phase branch. Setting g to zero as a control predicts no change.
This is a conditional energy difference. A common rest offset remains
invisible. The 14,376,321 load-only links have no charge-transfer signal.

The quiet exclusions are also informative.

* 70,805,642 include a double. The [registered release](../../SPEC.md) excludes doubles.
* VV, UU and LL account for 27,844,562. Identical labels have only one
  arrangement. Its mean above its own minimum is trivially zero, with no
  second line to measure.
* 70,706,194 give CC. Equal sharp colours and distinct sharp colours can
  produce identical terminal load and charge records at every count. The
  isolated sharp excess would be zero or π/4 respectively. Assigning either
  to an entry would require another comparison.

## Three addressable distinctions

The bit at **zero-based** ordinal i is bit i modulo 8 of byte floor(i/8),
least significant first. Padding is zero. Subtract one from the Collider's
displayed entry before querying the Python functions.

| Directory group | Python function | Set bit | Set / total |
| --- | --- | --- | ---: |
| formed_to_third/−3 | [third_eligible](contact_refine.bin) | UL | 127,764 / 210,222 |
| formed_to_third/0 | [neutral_eligible](contact_neutral.bin) | UV | 82,260 / 420,776 |
| held_to_nonsingle/0 | [held_eligible](contact_held.bin) | UV | 1,193,364 / 2,390,006 |

For the first group the other 82,458 are UD. The second includes 82,379 LD
and 256,137 UU or LL. The third has 1,196,642 LD. A second decoder using
the receiver's load alone reproduced all three bit strings. In the remaining
zero-change booking group both loads are already one and charge agrees.

## Reproduce a lookup or the full scan

Use the published [directory](https://ldc.floatingpragma.ai/LSS/data/reciprocal_seam_v4/directory.json)
and its contacts object, the [pinned manifest](../slice202/receipts/level202-r13952/manifest.json)
and the corresponding material files. Set SOURCE to the level202-r13952
directory. LINKS can be its material folder or a verified copy of neighbors.u32,
reverse.u8, core-mask.u8 and keys.u64. HOMES must be a fresh scratch path
for the first projection. Run from the repository root with Python 3.11 or later.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference.contact_refine
.venv/bin/python -B -W error -m "$m"
.venv/bin/python -B -W error -m "$m" --directory "$DIRECTORY" --contacts "$CONTACTS" \
  --links "$LINKS" --homes "$HOMES" --project "$SOURCE"
.venv/bin/python -B -W error -m "$m" --directory "$DIRECTORY" --contacts "$CONTACTS" \
  --links "$LINKS" --homes "$HOMES" --lookup quiet 1
~~~

Offline replay checks the masks and receipt arithmetic. The full scan verifies
the pinned SHA-256 digests and streams rows.u8 and electric.i8 once each.
The 592,081,058-byte projection stores the load at column 1 of each 48-byte
row followed by the signed charge at column 6 of each 8-byte electric record,
both indexed from zero. Omit `--project` to reuse this file. No absolute
electric field is inferred from those charges.

Each decoded directory identifier is 3 × row + slot. The scan authenticates
the pages, checks ordering, both slot directions, each core membership and
booking class, and matches primary endpoint totals to three slots per
reporting home separately for every load and charge. Histograms follow the
smaller row first for primary pairs and the issuer first for bookings.
An independent count over all 437,981,184 core pairs, subtracting strict
and abstention histograms, reproduced every quiet bin.
The lookup checks its page and both homes. Twenty lookups across quiet and
the three indexed groups, including a page boundary and the final record,
also matched direct reads at both endpoints in the mounted source.
