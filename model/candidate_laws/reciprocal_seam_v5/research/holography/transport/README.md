# Can one negative signal follow a route outside a plane?

**Yes, on a prepared guide in the reconstructed coordinates.**
Five stations compare repeated readings of a single negative charge.
On the same specimen they can see it cross all four contacts, turn
out of the plane and come back. Removing all intermediate detectors
leaves a nonzero chance of reflection and transmission. Even a single
binary question, chosen before release, lets the stations change the
mean final position in three independent directions.

The result concerns a **guided charge**. The first receipts fix neither
proper distances nor durations. The apparatus supplies the continuing
release. This leaves free motion through a volume, species, spin,
exchange statistics and rest energy undecided.

[Survey and withheld receivers](SURVEY.md) · [Persistence proof](PASSAGE.md)
· [Steering and errors](CONTROL.md) · [Selection](PLAN.md) · [Phase test](STEERING.md)

## 2b · Where the stations are

Use the [Level 202 primary](../../../cloud/receipts/level202-r13952/manifest.json),
release `20261216-recorded-seam-v5`, campaign `20261216-v5-r13952-02`,
seed 2026120202, shot 0, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The [central sample](../../../openwave/world/lens_archive.md) and
[additional contacts](../../../openwave/row_04/field_extra.md) register
the route and its earlier services. Selection uses the reports and
exploratory calculations of possible openings. It gives no prevalence
estimate for the sphere.

Add 1597150000 to the following names. The order of the five detectors is

    790 -- 796 -- 785 -- 1106 -- 1118 (observer 0)
                   |
                  787 (optional)

In the seven receivers' four World displays, the five stations span
three directions. The [survey](SURVEY.md) proves more. Under the stated
count rule, including two short comparisons with 796, the five lifted
points span four dimensions. **Every common linear projection of rank
three** then leaves a route outside any plane. Dropping one comparison
permits a planar answer. This is a local result about the reconstruction.

## 1 · How the guide opens

Shot zero leaves doubles at 790, 785 and 1118 and fails the test. On sharp
replicas keep its initial stocks, enrollment and priority. The
[registration](registration.py) includes every offer at a station or
exit and follows both endpoints back through all earlier offers.
There are 24 contacts. The priority at disjoint contacts can tie.
The larger network after these dependencies plays no role in the guard.

A successful path has five terminal singles and doubles at
787,799,1107,1113,1119. A successful branch adds 787 as a single and
moves its wall to 784. Count **every** opening. For a sharp primary
readout the [write](../../../dynamics.py) has one, two or four equal
probabilities. Propagate integer weights with denominator four per
contact, summing over the other reports. Retain the active charges
and links. The six and one possibilities below exhaust the two guards.
Exactly one negative follows in each case.

## 2a · What the stations see

The [Collider](collider.mjs) repeats the sharp pass with fresh addressed
draws 1 through 65,536 on the fixed inputs. It finds **87 paths and
six branches**. The other 65,443 pass neither guard. Each row gives the
starting charges in thirds of the electric unit, the exact probability
numerator over 32,768 and the number of openings. All internal release
links are zero except in the fourth row, where 1106 reads +3 toward 1118.
The electric reference and opening stocks are additional preparation
data. They cannot be decoded from the first receipts alone.

| Charges along the guide | Weight | Openings | Visit all five | Return across the guide |
|---|---:|---:|---:|---:|
| 0,+1,+1,0,−3 | 12 | 20 | 63 | 60 |
| −3,+1,+1,0,0 | 12 | 21 | 61 | 59 |
| 0,+1,+1,−3,+1 | 6 | 8 | 64 | 59 |
| −3,+1,+1,0,+1 | 6 | 13 | 64 | 59 |
| 0,−3,+1,0,+1 | 8 | 17 | 64 | 61 |
| 0,+1,−3,0,+1 | 3 | 8 | 63 | 60 |
| 0,+1,−3,0,+1,+1 | 3 | 6 | 63 | 57 |

The last two columns concern a **separate balanced pilot**. Supply 64
sharp copies per row, hold the exterior fixed and repeat the
[specified release](../../../SPEC.md#release-and-detection).
Each station counts matched records from release, waits included.
A list consists of three such counts.

1. Compare 785 with 1106.
2. Compare 785 with 796 and 1106 with 1118.
3. Compare 790 with 796. On the branch also compare 785 with 787.

At each of 144 counts ask only where the unique negative is. Use the
local negative-charge projector on a single. Equivalently, on the
registered reference its starting charge plus the outward internal
field changes is −3. A binary test records only that predicate.
Recording every link or the positive colours would change the experiment.
Stations can compare their answers later by preparation, repetition and
matched count. A monitored history is one specimen. A free probability
at another stop requires another copy.

**379 of 384** monitored path copies visit all five. **358** show
one endpoint, then the opposite endpoint, then the first again.
On the branch 62 of 64 visit all six. These frequencies describe the
fixed simulated sample. The [interference test](PASSAGE.md) distinguishes
a permanently monitored walk from a free release. Without intermediate
questions, a uniform stop among **any nine consecutive list boundaries**
gives each station more than a 1/900 chance of detection. This also
holds for the side branch. The [direction test](CONTROL.md)
uses a single question or none and includes both answers. It works across
all seven preparations without selecting a hidden label.

## Reproduce

Use the OPH requirements, Node 22 and a checkout of the
[Large Defect Collider](https://github.com/muellerberndt/large-defect-collider/tree/bdc6d678ede93b2f9f143dc8f764bf515510fa3f)
at `bdc6d678ede93b2f9f143dc8f764bf515510fa3f`. From the OPH root run

```sh
export OPH_LDC_ROOT=../large-defect-collider
export OPENBLAS_NUM_THREADS=1 SYMPY_GROUND_TYPES=python
d=model/candidate_laws/reciprocal_seam_v5/research/holography/transport
python -m pytest -q -W error -o consider_namespace_packages=true "$d"
```

With the environment variable unset, only the external rerun skips.
[The adapter](collider.mjs) checks the source digests after line ending
normalization. The adapter exposes the original single-contact routine
in memory. Within a disjoint set it cancels the spectator factor on
each call and pays each inactive link once. The
[independent OPH calculation](independent.py) exponentiates the complete
matched generator. It checks every stopped probability and reconstructs
each monitored answer from the first 52 bits of the specified SHA-256
draw. The [primary audit](test_release.py) checks both archived electric
copies at all 24 offers, every rejected index by load and every opened
word and link by an independent sharp replay. To regenerate both receipts, run

```sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.transport
python -m "$m.replay" "$OPH_LDC_ROOT" --write
python -m "$m.detector"
```

[Collider receipt](collider.json) stores every accepted shot index,
the 448 histories and the calculated distributions rounded to ten
decimals. The complement of the shot lists records the rejections.
Stock words are simulator audit data only. [Count receipt](counts.json)
contains aggregate draws from the calculated responses, in the same row
order as the Collider receipt. All follow-up records are simulations.
