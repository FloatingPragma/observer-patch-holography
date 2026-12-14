# What gravity could each catalogue address hide?

**There is no measured gravitational mass for any v4 entry.** The lookup reports a different quantity. If an isolated static source were centred at the listed home, how large could its exterior effect be before it contradicted the order of the records? The two tests below use different size assumptions. A ceiling measures the resolving power of a comparison. A higher ceiling gives no evidence that one excitation is heavier than another.

**[Larger groups](collective_index.md)** have a separate lookup for all 885,430 member homes. Use [the combined query](group_return.md#reproduce) to see their clock limits alongside the energy needed to excite motion. The stricter [seven-station test](../row_27/shell_order.md) and [two extra reports](../row_27/shell_ray.md) illustrate how enlarging an observer set can disqualify a geometric interpretation.

[Lookup and builder](gravity_index.py) · [All group counts and digests](gravity_index.json) · [Checks](test_gravity_index.py) · [Clock proof and a four-observer control](catalogue_clock.md) · [Loaded and empty apparatus](weigh.md)

## Which records were used?

On the [v4 primary](../slice202/CATALOGUE.md) of release `20261203-electric-seams-v1`, Level 202 radius 13,952, seed 2026120202, observer 0 received 284,099,809 initial records including home. We verified the [manifest](../slice202/receipts/level202-r13952/manifest.json) SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07` and joined the central journal to the sorted native offsets. D is the entry of the initial report at observer 0. There is no measurement of when that home made a later repair. The conditional geometry concerns the primary histories. Attaching it to a particular excitation, especially on a later release, is a separate hypothesis.

Use the first slot stored by the [catalogue directory](https://ldc.floatingpragma.ai/LSS/data/reciprocal_seam_v4/directory.json) for each footprint, the issuer for each release, and the row holding the directed slot for each contact. The selected home labels the test. Its position at the centre of a spherical source is **supplied**. In particular a footprint can span several seams, and it need not enclose one particle. The groups overlap. Contact counts include quiet, abstained and boundary entries and booked comparisons. These counts cannot be added to count bodies.

| Address family | Entries checked | No central report | Last tick only | Compactness if C is at least 2R away | Mass length with same assumption and 2D ≤ T | Mass length with exterior neighbour |
|---|---:|---:|---:|---:|---:|---:|
| 104 footprint classes | 11,435,610 | 283,281 | 1,097 | 11,151,232 | 2,786,814 | 11,151,231 |
| 6 prepared release groups | 164,592 | 4,035 | 23 | 160,534 | 40,188 | 160,534 |
| 25 contact groups | 490,743,089 | 13,218,159 | 81,314 | 477,443,615 | 119,328,885 | 477,443,593 |

One contact is anchored at observer 0 itself. The neighbour test also omits D from 1 to 3. The count of releases at each D agrees with the separate [arrival records](../rest_reference/arrivals.md) entry by entry. No blank, support correction or calibration of a physical boundary is inferred from this agreement.

## Two conditional bounds

Use the [clock comparison](catalogue_clock.md#clock-and-spatial-assumptions) on one candidate at a time. Require equally calibrated local proper ticks, static spherical geometry, monotone outward lapse and exact correspondence of physical optical accessibility with both the recorded dependencies and the specified absences. Take light speed one, C = observer 0, A = the anchor and T = 13,952. Require a vacuum exterior of zero cosmological term between the boundary R and C. Include any unresolved stress, including fields outside a charged source, before applying this premise. With lapse N and 0 < D < T the certified order gives

    1 ≤ α = N(C)/N(A) < U = 1 + 1/(T−D).

**A receiver at least twice the boundary radius away.** Suppose r_C ≥ 2R in areal coordinates. This comparison needs no enrolled neighbour on the rim. The vacuum law gives, for compactness h = 2μ/R and mass length μ,

    U² > [N(C)/N(R)]² ≥ (1−h/2)/(1−h),
    h < H = (U²−1)/(U²−1/2).

When J = T−D ≥ D the cone also covers A(D). If A's event j is assigned time β+αj on C's scale, reciprocal access from C(0) to A(D) and A(J) to C(T) gives optical distance d ≤ β+αD and d ≤ T−β−αJ. Adding yields 2d ≤ 2D+(α−1)(D−J) ≤ 2D. For nonnegative enclosed mass, increasing areal radius and no faster shortcut, the radial proper distance is at least r_C and optical distance in C units is at least the proper distance. Thus 2R ≤ d ≤ D and μ < DH/4.

**A neighbour on or outside the rim.** Replace the assumed ratio by requiring an enrolled neighbour at or beyond R. Its two reciprocal first exchanges and the [survey proof](catalogue_clock.md) then bound the rim size. The lookup returns the resulting second conditional ceiling separately, in light travel per central proper tick. It does not select a suitable neighbour or interpret an abstention as an enrolled edge.

## The decisive example

For `release/2`, entry 18,373, observer 0 first hears issuer 1565594273 at count 3,728. The neighbour bound is μ < .000097841. [Two admissible reconstructions](catalogue_clock.md#how-close-a-nonzero-source-can-come) match the restricted order on 44,670 records, one with zero mass and the other with μ > .0000974807. This is a limit on that inference even if reading the exact archived order costs nothing. A smaller receiver clock unit changes the length unit, leaving the ambiguity intact.

## How to get a weight

The [paired blank experiment](catalogue_volume.md) detects an added neutral occupant on all twelve settings through occupancy. Charge and electric readings alone can miss it. [A timed interaction](../row_27/catalogue_echo.md) returns in six local counts under both field settings despite different exchange costs. Neither is an independent exterior volume or proper light delay. The [first-arrival calibration](prompt_balance.md) on a different preparation cannot be transferred to this catalogue by assuming a common geometry.

Start with the four named histories above. Keep A, its neighbours and C fixed. Compare the same body present and absent, retain occupancy and measure the boundary or volume separately on two nested regions. Check which neighbours are on the exterior and whether a tagged signal has the required time and bearing. Use the [two-region inversion](annular_mass.md) and [subtraction](weigh.md) only after establishing the proper calibration, exterior and support contributions. The bound above alone admits no attribution of mass to an excitation.

## Use the lookup

Run in the repository root. Entries are one-based. Exact upper limits are fractions. A null indicates missing evidence. The two compressed tables in [gravity_dates](gravity_dates/) cover all footprint and release addresses.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.gravity_index" --group release/2 --entry 18373
python -B -m "$p.gravity_index" --group shape/1 --entry 1
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_gravity_index"
~~~

For the larger contact table provide the directory with all three files via `--data`. To regenerate it use the [index inputs](../rest_reference/energy_index.md) from this same run. Supply the contact directory JSON, the directory of `contacts.bin`, `footprints.bin` and `eligible.bin`, and the observation directory with the central journal and material keys. The target output directory must be new. Rebuild verifies the manifest, source tables, every page, the projection of journal dates and every decoded group.

~~~sh
python -B -m "$p.gravity_index" --directory "$DIRECTORY" --work "$WORK" --archive "$OBSERVATIONS" --rebuild "$OUTPUT"
python -B -m "$p.gravity_index" --data "$OUTPUT" --include-contacts
~~~

Within each family concatenate groups in JSON order. Each page contains a little-endian uint32 entry count and compressed byte length, then zlib data. Transpose two lanes to read little-endian uint16 differences and accumulate modulo 65536, starting from zero on each page. Date 65535 marks no report. Group digests cover uncompressed little-endian dates.
