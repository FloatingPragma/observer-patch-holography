# Recovering the seven histories before choosing their overlap

[Surface comparison](SURFACE.md) · [Level 202 receipt](prefix.json) · [Proof](interface/README.md#recovering-the-stop-and-membership-from-a-marked-core) · [Independent Level 3 control](audit/prefix/README.md) · [Observer coordinates](README.md)

**2b · Question.** Can the observers obtain the common set itself, including the stopping rule, from the service comparisons on the marked surface? What part of that construction fits inside the region reached by observer 0's own certified first reports?

Use the seven named receivers of [this register](README.md#the-records), the [Level 202 manifest](../../../cloud/receipts/level202-r13952/manifest.json) with SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`, and the reporting cut of 292,008,385 homes. The larger stored array contains 296,040,529 homes. A home inside the cut records its opening load, ordered slots, reciprocal attendance and whether a service partner lies outside. The [projection](prefix.py) checks the five input files against the manifest. It reduces the sharp initial label to the measured load and uses only service presence for routing. The signed values check reciprocity. A zero current can be a service. No journal or previously derived overlap is read by [the route computation](prefix.cpp). The original names associate measurements at a service and order the output for comparison.

## The stopping rule

For receiver $o$ let $d_o(x)$ be shortest contact count inside the reporting cut. Denote the first possible external count by
$$
m_o=1+\min_{x\,\mathrm{with\ a\ serviced\ exit}}d_o(x).
$$
Any path leaving the cut has taken at least $m_o$ steps when it first leaves. At least one such contact is reachable in $m_o$ steps. Therefore every path realizing a first report of version below $m_o$ lies inside, including all tied first slots. Enumerate every origin at smaller counts. Include its opening load and the least realizing first slot **at the receiver**, with slot 3 reserved for home. The [Lean result](interface/Interface.lean) proves the prefix implication. The first excluded version is a bound on what the cut certifies. It is not the receiver's final seal in a complete sphere.

## Full comparison

After predicting all rows, compare against the [raw journal digests](../../../cloud/receipts/level202-r13952/journals/histories.json). The stream for each receiver contains the matched key, local version, opening load and supplier slot in that order. The uncompressed format is little-endian `<QIBB`, 14 bytes per record. All seven counts, last versions and SHA-256 digests agree. These are digest comparisons of complete streams. The [smaller overlap test](SURFACE.md) separately compares individual fields.

| Receiver | Predicted origins | Last included version | First exit | Origins beyond C’s stop | Least C radius for all realizing pairs |
|---|---:|---:|---:|---:|---:|
| C, observer 0 | 284,099,809 | 13,952 | 13,953 | 0 | 13,952 |
| A₀ | 284,072,118 | 13,951 | 13,952 | 0 | 13,952 |
| A₁ | 284,049,564 | 13,951 | 13,952 | 0 | 13,952 |
| A₂ | 284,073,174 | 13,951 | 13,952 | 0 | 13,952 |
| B | 152,777,979 | 10,238 | 10,239 | 4,539 | 13,954 |
| B⁻ | 152,777,979 | 10,237 | 10,238 | 4,539 | 13,954 |
| B⁺ | 152,777,979 | 10,239 | 10,240 | 4,539 | 13,954 |

The **1,594,628,602 records** contain **284,104,348 distinct origins**. Independently intersecting the seven predicted sets gives **152,773,440**. Their ordered key digest agrees with the prior join. The same 4,539 other origins appear for all three distant receivers and for no near one. In [the receipt](prefix.json), membership mask 112 denotes exactly those three receivers and mask 127 denotes all seven. Mask 0 includes stored homes outside the reporting cut.

## What fits within observer 0's reach?

Consider the induced ball of homes at in-core count at most $R$ from C. For every target minimize, among the shortest routes giving the winning slot, the largest in-core C count attained anywhere on the route. This is the [depth lemma](SURFACE.md#replacing-even-the-interface-arrivals-by-extra-contacts) with a different height. A target outside the ball cannot have a realizing path inside. For each receiver the number of pairs requiring more than 13,952 equals the number of origins outside C's ball. Hence **every other pair admits a realizing path inside that ball**, including every pair on the seven-way overlap. The same reasoning works with ties, for which a shortest path using a different slot would be insufficient.

**Corollary.** Given the seven stop versions and the matched services and opening loads on C's certified ball, restrict routing to that ball, truncate at each stop, then intersect the lists. The result is the same overlap and all its first entries. Restriction cannot create shorter routes or new members. The measured height certificate supplies the reverse inclusion. The upper bound $d_C(B)+t_B\le 13952$ alone would have certified B only through version 10,224. The last fourteen versions require the additional comparison.

A contact radius of 13,954 is necessary and sufficient for realizing all seven recorded prefixes given the stops. The two extra layers are measured in the reporting graph. They do not supply C with versions beyond its certified stop. The five exterior rings in the [other experiment](SURFACE.md) start from a much smaller set, the intersection itself. C's own journal lists first deliveries. It does not by itself contain every intermediate service report required for either test.

## Replay

From the repository root, with `pkg`, `scratch`, `input`, joined rows and contact files as in [the setup](README.md#reproduction), run the following once in the fresh staging directory.

~~~sh
python -B -m "$pkg.prefix" "$scratch/layout" "$input/material" "$scratch/rows"
~~~

The private intermediate file `prefix.bin` is a six-byte projection per stored home. Its accompanying digest file is in the same temporary directory. [The independent check](audit/prefix/README.md) also compares a small cut byte for byte and removes zero-current services as a failure control.
