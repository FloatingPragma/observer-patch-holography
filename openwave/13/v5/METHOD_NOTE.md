# OW-13 · From the measured frequencies to persistence

**Scope**: Ten prepared singles on one v5 guide with coherent electric
links and a fixed exterior. At each chosen stop use independent releases.
The same probability bounds apply at every stop. These are terminal
ensemble predictions. They do not describe an observed unbroken
trajectory of three specified constituents.

### Which evolution is being compared?

Verify the [ten addresses and matched layers](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/baryons/GUIDE.md)
in the shared reconstruction. The shorthand (6,2), (7,1,5), (4,8,0), (3)
lists the left positions of the active edges. The primary preserves each
all-single input, including its relative phase, since the recorded load
pairs all agree. A read of absolute electric links would defeat this
condition. [The embedding](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_13/embedding.py) checks every adjacent
permutation and electric cut on 1,260 layouts with five independent
signed colour directions. The [v5 release](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/SPEC.md#release-and-detection)
uses that same sector. This is the reason the earlier numerical basis
applies here.

On the input to each layer add the internal squared link readings divided
by 108 and π/2 times the odd probability of each active exchange. Sum
over the period. If the corresponding operator at release is $D$ and
one period is $U$, retain the equal-phase blocks
$F=\sum_\theta P_\theta D P_\theta$. This is the mean over arbitrarily
many complete periods because unequal-phase terms have zero Cesàro
mean. It commutes with $U$. The [numerical calibration](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_13/README.md)
gives four lines below 3.905 and the next above 4.115 in this price.
The price comparison uses the registered duration convention.

### Persistence and split control

The [16 probes per effect and offset](data/lines.json) give the four
diagonals and sums of pairs with relative phase 1 or i. Polarization
recovers every entry of the compressed Hermitian effect. The
[replay](headline.py) tests the signed bounds by integer minors with
allowances. For any stop write the time as complete periods and the last
zero to three layers. The four-line space is invariant over complete
periods. The four tested offsets therefore cover all ages and mixtures.

There is a second terminal detector. Let $W$ contain the signed colour
columns, $C$ select three equal-colour pairs and $P$ project onto three
even exchange signs. Multiplication on those columns gives
$3W^T C W=W^T P W$. A separate adjacency flag depends only on layout,
so the same identity holds with it. This explains why the lower bound
for three direct matches is one third of the bound for the signs.

Order the six positive readings along the guide at the chosen stop.
Use alternating colour triples on ranks 123 and 456 at every layout.
Allowing coherent sums over all partitions would span the whole signed
sector. The bound below uses only this specified division.
For an input supported wholly on these two triples, weight
on a given low line is at most that line's split probability $s_i$ by
Cauchy–Schwarz. With the other lines above 4.55, the mean is bounded
below by $4.55-\sum_{i=1}^8 (4.55-f_i)s_i$, above 4.42 after allowances.
The conserved mean excludes that whole subspace on the joined release.
The [other cuts and imperfect-launch bound](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_13/README.md#an-imperfect-preparation-and-two-local-readers)
make different comparisons. At lag twelve the endpoint control can imitate
a low launch. No unrestricted physical dissociation threshold follows.

Run the [bounded verification](DATA.md) or [full tests](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_13/test_lines.py)
from the RER root with `python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/openwave/row_13`.
These are finite numerical and algebraic checks. The spectral assumptions
are stated in [PREMISES.md](PREMISES.md).
