# Recoil of larger dressed charges in Interval Echo

This sweep compares an ordinary phase impulse and a local vacancy flag on
the same rested negative charge. It extends the [15-port recoil comparison](../mass_blind_recoil/README.md)
to 64 ring, dressing and contrast settings. The schedule holds translation
indices 2, $\lfloor L/5\rfloor$, $\lfloor L/3\rfloor$ and $\lfloor L/2\rfloor$
after using index 1 to set a cosine forecast. It uses no experimental lepton
masses. Each appointment retains separately the recoil interval, the accepted
line probability interval for both probes, and the phase draws. A control
omitting the intervention forbids nonzero outgoing momentum by translation
symmetry. [Executable](measure.py) · [Checks against the complete 15-port basis](test_search.py)

The registered contrast is eight. The changed law is contrast four on the
same loads, routing and phase read. Both use widths 15, 21, 31, 45 and 63 and
the odd alternating cores from one through eleven defects. Four registered-law
settings also use thirteen defects. The net load is exactly −1 in every case.
The underlying nearest-neighbor contact is checked on all nine blank-memory
inputs against the registered Interval Echo law. The 15-port guide and
one-, three- and five-defect preparation come from the [native ring write experiment](../mobile_bound/README.md).
Longer rings and other preparations use a declared uniform periodic guide
with the same local law. The apparatus supplies the phase ramp, coherent
clock and ideal energy selection. Its data address prepared material bands.
A level-202 result needs an actual strict carrier route and a source map for
that preparation.

## What the observers can distinguish

Across the 256 held appointments, 185 operator recoil intervals are strictly
positive and 71 overlap zero. The sampled phase-ramp clock resolves a positive
recoil in 179 appointments and the local vacancy flag in 153. The two detectors unwrap their reference
phases in 236 appointments. Their rest-subtracted recoil intervals overlap
at every one of those appointments. At registered contrast eight, both
detectors resolve the sign for every held setting of the vacancy and
three-defect core. For the seven-defect core, the phase ramp resolves
18 of 20 positive clock differences and the vacancy flag resolves 11 of 20.

At 63 ports with five defects and $q=2\pi/3$, the ramp accepts the selected
line at least 1.57039% of all starts. The local vacancy flag accepts at most
$3.466\times10^{-11}$. The ratio is greater than **453 million**. The recoil
is bounded to $[1.6312704,1.6312865]\times10^{-6}$ exchange units. The
nine-defect case at 45 ports has a larger detector contrast, above two
billion, with a recoil interval that overlaps zero. Detector acceptance and
evidence for nonzero recoil answer different questions.

Using the corrected shell calculation, the compared bands have no common
shell speed at any of the 40 matched width, contrast and momentum settings.
The same test rejects each of the 326 triple and momentum comparisons for
which all three recoil intervals are strictly positive. There are 74 triples
with positive recoil at all four held momenta. Each fails the common shell.
The one-cosine forecast misses twelve held
intervals at contrast four. Those twelve comprise eight three-defect
settings and all four held settings for eleven defects on the 15-port ring.
These results concern the chosen bound-core construction and its clocks.

## Which finite premise the comparison establishes

For an odd alternating word of $d>1$ defects with four or more unit loads,
the diagonal energy of the sharp core above the filled host is
$A=\kappa(4d-2)+(d+1)/2$. Every translated sharp word belongs to that same
orbit. A word with $r\ge2$ separate runs has contrast at most $4d-2r$ and at
most $d+r$ unequal bonds. One nonalternating run loses at least one internal
contrast-four bond. These bounds place the row sums of the complement at
or below $B=\kappa(4d-4)+d+2$. Each momentum contains one sharp core.
Min–max therefore puts exactly one isolated upper line above $B$ whenever
$A>B$. The one-vacancy line is a single state in each momentum block. This
identifies which line the observer's energy selection admits in the
declared preparation. [Finite bound-core argument](../mobile_bound/README.md#binding-and-energy-resolution)

The program generates exact load-word neighbors from the native contact
table in a packed basis. It keeps complete layers of translated words so a
capped calculation still evaluates every component of the residual of its
trial eigenvector. For a Rayleigh estimate $\mu>B$ and full residual norm
$r$, the isolated eigenvalue lies between $\mu$ and $\mu+r^2/(\mu-B)$.
The code carries a declared $4\times10^{-12}$ per-energy numerical
allowance and the corresponding vector error through both probes and every
recoil difference. A completed case may retain an interval crossing zero.
The sampled clocks use fresh draws from the computed outcome laws. A clock
can resolve the phase against the sharp reference and still leave the much
smaller difference from the independently decoded rest line unresolved.

The reported squared shell speed tests whether the measured formation line
and the measured recoil share one calibration in lattice momentum across
the prepared charges. The detector probability is for the ideal energy
selection in that band. A lepton assignment also needs a route and clock
calibration, plus charge, spin and decay records on the same carrier.

## Replay and compute budget

Install Python with NumPy, SciPy, Numba and NetworkX. From the RER root, run
with one numerical thread per worker. The first command checks one actual
15-port ring fixture and one wider declared ring in about three seconds on
the local ARM machine after the compiler cache is warm.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
python -B -m model.candidate_laws.interval_echo.openwave.row_11_spectrum.broad_recoil.measure \
  --output-dir /tmp/ie-broad-smoke --workers 3 --seconds 100 --quick
python -B -m pytest -q model/candidate_laws/interval_echo/openwave/row_11_spectrum/broad_recoil
python -B -m model.candidate_laws.interval_echo.openwave.row_11_spectrum.broad_recoil.measure \
  --output-dir /tmp/ie-broad-full --workers 10 --seconds 3000 \
  --max-vertices 1200000 --max-depth 30
```

The manifest binds the exact sources, local fixture, plan and clock settings.
Each atomic `Lxx-dxx-kxx.json` receipt keeps its latest completed layer.
`progress.json` distinguishes completed comparisons, retained partial
checkpoints and worker failures. A replay to the same directory resumes an
identical plan. It skips completed cases. Increasing the basis cap requires
a fresh output directory. The receipt records the full composition count,
the solved basis size and the boundary size for each case. Exact enumeration
of the 63-port thirteen-defect composition alone would have
285,140,212,254,612 translation orbits. The connected upper-line computation
can leave most of this basis outside the solved subspace while still bounding
its influence through the residual and the complement ceiling.

## Cloud replay and recovered comparisons

The first cloud replay used ten single-thread workers and wrote 60 completed
comparisons in 14.645 seconds. Four contrast-four workers stopped when a
NumPy boolean from the cosine comparison reached the JSON writer. The raw
archive retains their errors and incomplete checkpoints for
`L15-d03-k04`, `L21-d03-k04`, `L31-d03-k04` and `L15-d11-k04`.
Converting the comparison to a built-in boolean repaired those four cases.
The corrected local replay used the same orbit and depth ceilings for all
64 cases. It took 35.011 seconds with five workers and produced completed
receipts for the four cases. All 300 matching cloud and local moving-line
recoil intervals overlap and agree on whether they resolve a sign. The
largest difference between the point recoil estimates is $6.53\times10^{-15}$.

The original cloud shell column applied the sharp reference only once in
the sum of the two formation energies. If $E_m=A+e_m$ and $E_0=A+e_0$, the
factor in $E_m^2-E_0^2$ is $(e_m-e_0)(2A+e_m+e_0)$. The reported shell tests
use the corrected monotone endpoints calculated from the retained clock
reference, line intervals and momentum. The raw archive preserves the
first computation and all outcome records.

## Retrieve and inspect the records

The raw and recovered archives are in private S3 in `us-east-1` and together
take under 1 MB to download. Use an authorized AWS profile. The run receipt
records sizes, SHA-256 digests, the source bundle, and verification that both
the EC2 instance and its root disk were deleted. [Run receipt](aws_run.json)

```sh
PREFIX=s3://oph-lss202-484819296236-us-east-1/runs/20261130-dressed-recoil-ZYIBvx
mkdir -p /tmp/ie-aws-records/raw /tmp/ie-aws-records/recovered
cd /tmp/ie-aws-records
aws s3 cp "$PREFIX/review.json" . --region us-east-1
aws s3 cp "$PREFIX/records.tar.gz" . --region us-east-1
aws s3 cp "$PREFIX/recovered-records.tar.gz" . --region us-east-1
python3 - <<'PY'
from hashlib import sha256
import json
from pathlib import Path
review = json.loads(Path('review.json').read_text())
for item in (review['aws_run']['raw_records'], review['recovery']['records']):
    artifact = Path(item['s3_uri'].rsplit('/', 1)[-1]).read_bytes()
    assert len(artifact) == item['bytes'] and sha256(artifact).hexdigest() == item['sha256']
PY
tar -xzf records.tar.gz -C raw
tar -xzf recovered-records.tar.gz -C recovered
```

From the RER checkout, recompute the corrected summary using only Python's
standard library.

```sh
python3 -m model.candidate_laws.interval_echo.openwave.row_11_spectrum.broad_recoil.review \
  /tmp/ie-aws-records/raw/records/interval_echo /tmp/ie-aws-records/recovered
```
