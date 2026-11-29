# Reading an optical mark and its clock on the same sphere material

Both simulated laboratories resolved a change of the orbital clock on **all 18 naturally formed singleton marks** in the first 4,096 addresses of each of the level-12 and level-13 screens combined. Each screen supplied nine. The two readers also resolved a change on **142 of the 198 unmarked companion ports** in those cells. The sector and time-sensitive comparison are joint outcomes on the material of the same return. The clock operation replays the cell's posted timing word at its calibrated weak contrast. [Original formation windows](formation.json.gz) · [Acquisition design](DESIGN.md) · [Original-start counts](counts.json.gz)

| Source panel | Marked ports with resolved temporal change | Unmarked ports with resolved temporal change |
| --- | ---: | ---: |
| Level 12, all singletons in the window | 9 / 9 | 68 / 99 |
| Level 13, all singletons in the window | 9 / 9 | 74 / 99 |
| Level 12, first 16 consecutive cells | 93 / 103 | 88 / 89 |
| Level 13, first 16 consecutive cells | 101 / 118 | 73 / 74 |

The four unfiltered returns used for rest/clock studies come from level-13 cell 0. That cell has six marked ports. In a reciprocal lookup across all **600** enrolled ports, each of the four archived source preparations had exactly one match in the other station's combined optical label and time-resolved comparison record. The lookup uses the marks and the measured curve at 22 exposures. Address labels enter only to identify the returned match. In a test that allows another source to have a different axial population, the port-1 frequency standard by itself admits multiple marked ports. Port 8 of the same cell passes this shorter frequency test to 1,024 words. Both observers exclude it from the full calibrated interval at extended exposure. Only one of the 18 dynamically resolved natural singleton marks matches any of the four rate standards under the extended test. These are identity results for particular preparations and the recorded comparisons. Species identity and rest energy require their own inferences. [All matches and exclusions](results.json) · [Extended design](LONG_DESIGN.md) · [Long-exposure records](long_counts.json.gz)

## The finite inference

A delayed return and an untreated reference undergo a full-register SWAP comparison. The stations retain its sign. Two calibrated orbital spectrometers then read the two sector labels on the same material. The two-site number projector commutes with SWAP. If the launch partner is sharp in sector \(b\), an unlike pair gives one mark and a negative SWAP probability of one half. For matched sharp-sector pure returns the probability of observing a negative sign together with two completed readings of \(b\) is

\[
  a^2\,\frac{1-\left|\langle v_0\mid v_k\rangle\right|^2}{2},
  \qquad a=1-\frac{137}{65536}.
\]

Both failed optical deadlines are kept separately. An idle word gives zero negatives. Performing both optical pumps before the comparator also gives zero on the matched inputs because the pumps overwrite the orbital time record. Across deliberately mismatched sectors the shifted-reference control gave 998,220,157 negative signs in 1,996,488,704 original starts. The post-comparison read identified the one-mark pair. The code checks the compressed sign/label law against the full six-level pair instrument on both matched and shifted donors at every enrolled address. [Instrument and controls](measure.py) · [Finite commuting-measurement identities](SphereRead.lean)

The complete booking word on a sharp-sector port is a proper three-dimensional rotation. Write its angle per word as \(\alpha\), and \(z\) for the squared axial projection of the unfiltered launch material. Separate launch and delayed copies then give
\[
       2p_-(k)=1-\big[z+(1-z)\cos(k\alpha)\big]^2 .
\]
For each independent optical frequency interval the count decoder fits a single \(z\in[0,1]\) shared by the two laboratories and all exposures. It certifies exclusion by covering the full calibration envelope and bounding \(|\partial p_-/\partial\alpha|\le k\). Compatibility requires an explicit frequency and axial fraction inside both station intervals. Unresolved cases retain that designation. The formula admits opposite phase directions and integer turns per word. The full return-sign curve distinguishes more sources than a fitted frequency. [Independent count decoder](headline.py)

The original and extended studies comprise 42,781,900,800 simulated starts, accumulated by sampling the calculated categorical laws. The simultaneous 99% counting radius is 0.003023 on each binary probability for these acquisitions combined. This describes repeated model measurements conditional on the two screens and the supplied clock. The separate historical optical calibration has its own uncertainty. Combining two 99% coverage statements guarantees at least 98% without an independence assumption. The results do not establish a population prevalence beyond the specified windows. [Earlier independent timing calibration](../../row_02/rest_clock_closure/README.md)

## A challenged free contact on the same sources

For each original singleton, pair the marked port with its lowest numbered neighbor. A live comparison on separate stocks selects idle or active with equal probability. After applying the tested pair rule, compare the return with its parked reference. Two laboratories keep that sign and all three terminal optical readings. The three-port total minus the reference's one mark gives the two-material total before the final comparison. The commute with total count permits this inference even if the direct comparison moves the mark between its two arguments.

Every native trial with a completed panel returns one material mark. The quarter-exchange moves it without changing that number. In the common icosahedral conversion control, active-contact probability of a second mark ranges from **0.137743 to 0.398433** across the 18 individual inhomogeneous preparations. Both stations see creation at every address even after counting idle bookings and deadlines in the original denominator. Reset at an active mixed contact gives zero material marks. The tracial 5/18 challenge is an average on a different preparation. This test carries the actual sphere sources into the finite single-mark persistence theorem and exposes a deciding dependence of their observed number on the pair rule. The historical source of that rule remains unestablished. [Contact design](CONTACT_DESIGN.md) · [Three-port experiment](contact.py) · [Counts](contact_counts.json.gz) · [Independent count check](contact_headline.py) · [All-booking theorem](../number_closure/README.md)

## Replay and scope

Run `python3 -I -B headline.py` and `python3 -I -B contact_headline.py` from this directory for the compact readouts. From RER use the module prefix `model.candidate_laws.mamenas_visser.openwave.row_04.sphere_coincidence`. Its `measure`, `measure --long` and `contact` commands regenerate and compare every simulated count. The optional `extract '/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129'` command reads the source byte ranges and checks the attached excerpts. Both 4,096-word windows independently reproduce from the original formation random-number rule. The archive previously read back all 90 files and published their SHA-256 identities. This bounded extraction rereads only the indicated source ranges. [Formation archive inventory](../../../../../experiments/mamenas_visser_formation/manifest.json)
