# Can a receiver identify the launch and measure its charge profile together?

**Yes on selected trials of the signed ten.** At counts 52 and 64 a neutral
report identifies the N launch on at least 2.58% of attempts. On these same
reports the first three shells have positive mean charge and the next three
negative. A separate outcome identifies P and gives net charge +1 on at least
3.49% of attempts. The ideal test never interchanges the two launch classes.
A pair of fragments prepared two sweeps earlier can pass.

[Joint readings](coincidence.json) · [Receiver](coincidence.py) · [Checks](test_coincidence.py) · [Earlier profile](centre.md) · [One encounter](../row_13/fragment.md)

## Which records are compared?

Use the [same six launches](../row_13/escape.md#one-launch-and-one-release)
on the twelve holders 1557806156 through 1557806862. The wiring and
priorities come from release `20261203-electric-seams-v1`, Level 202,
radius 7,904, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The launches, isolated path, parked faces, zero exterior and collective
colour measurements are supplied in these simulations. Each observer
counts continuing records from release, including waits. Four counts
make one sweep. Stop once at the known age on each fresh copy.

1. Compare the occupied positions and charge differences across their
   boundary cuts. Preserve the colour alternatives. If the last occupied
   position is an upper U, the first nine are neutral. If it is a lower L,
   they carry +1 in units of e. Any other result fails.
2. Within this recorded word ask one yes/no question of the six colour
   slots. Its calibration below uses the **opposite** class and a
   fragment control. Yes with U reports N. Yes with L reports P.
3. On that same attempt take the mean position of the first nine occupied
   sites. Read their charge within one enrolled link of this centre and
   in each subsequent unit band out to six. The final companion is
   excluded. Every miss contributes zero. No further trial or routing
   choice depends on the signs of the shell means.

The age and full terminal word select the colour test. The earlier
[centre comparison](centre.md) sets the two ages and shell definition.
The design is exploratory. Terminal charge alone can misidentify P as N.

## A unique colour question in each word

On the [five-dimensional colour space](../row_13/escape.py), write d for
the unit product of the two three-colour determinants, using the six
colour slots in position order. Let D equal d except if colours three
and four occupy sites 5 and 6 respectively (sites start at zero). In
that case use

    D = [(I + S) − i(I − S)] d / 2,

where S swaps those two colour slots. This is the last active contact.
For a neutral word obtain the three P output colour columns at the stop.
For a positive word use the three N columns instead. Combine them with D
in a five-by-four matrix B. The test accepts the orthogonal complement
of its range.

Every one of 16,632 words of each kind at both stops has rank four
numerically. The least singular value exceeds .000035. The one remaining
ray is fixed up to phase. No target amplitude or radial score enters
its construction. A projector on this ray can be calibrated by preparing
the three opposing columns separately and comparing colour alternatives
within each word. Conditional colour tomography in any common basis
gives their rays. No phase between distinct words or columns is needed.
A collective colour analyser and enough copies to resolve rare words are
assumptions. The filter can depend on charge through the terminal word,
so its profile describes the accepted population.

The two class outcomes are exclusive because their words are disjoint.
Each kills the opposite class by linearity on its three launch columns.
This remains true for arbitrary coherent combinations within that class
and mixtures. Report the unconditional pass rate since the analyser may
abstain. It identifies the initial class on the specified family. It
does not recover the initial minority position or preserve an unknown
superposition of N and P.

### Which separated alternatives does this reject?

At any of the four boundaries just before a visit of the last sweep,
allow **every** word with three colours on either side of the central
cut and colour vector d. Include superpositions with their electric
writes. The first three matchings never cross that cut. Within either
half, exchanging two colours multiplies d by a scalar and any other
exchange leaves their order intact. At the fourth matching the middle
contact can act on both colour triples only in the case defining D.
All other transitions preserve colour order or multiply d by a scalar.
Consequently each output word has colour vector proportional to D,
including interference of different paths. The receiver rejects every
such alternative. It also rejects a terminal determinant pair with a
gap between the third and fourth colours.

The argument concerns a supplied fragment input or that projected
branch. It does not assign a measured trajectory to a free flight. The
limit is visible on the minimum-price word CCLCU00CCLCU with colour
vector d. Release this pair one sweep before either stop and both tag
probabilities vanish. Give it two sweeps and the N and P probabilities
at the count-52 detector are .001090 and .002051. At the count-64
detector they are .001440 and .002705. Earlier separations cannot be
excluded in general. Replacing the terminal colour by the equally mixed
five directions, preserving every word probability, gives either tag on
more than 2.8% of trials for any of the six-column inputs. This control
destroys the class guarantee while preserving the unfiltered profile.

## Joint predictions

The bounds below hold over all superpositions and mixtures of the three
launch columns of the appropriate class. Charge is in e per **original
attempt**. Dividing by a positive success rate preserves its sign.

| Comparison | Count 52 | Count 64 |
|---|---:|---:|
| N identified, net zero | 2.584–3.170% | 2.714–3.126% |
| P identified, net +1 | 3.498–7.239% | 3.642–7.624% |
| N, weakest of the three positive shell means | +.000445 | +.000032 |
| N, least negative of the next three shell means | −.000591 | −.000816 |
| N with three regional tags | .637–.707% | .630–.703% |
| P with three regional tags | 1.038–1.700% | 1.049–1.711% |

Entries are rounded extrema. For the last two rows additionally require
each consecutive group of three occupied ranks in the nine to contain
two colours and one U or L. The actual regional charges in thirds are
permutations of (2,−1,−1) for N and (−1,2,2) for P. This uses the same
records. On those N reports the enclosed charge at radii **3, 4 and 5**
exceeds .00006 e per launch and the complementary charge is negative.
At radius one the sign can reverse. The regional test does not establish
that the same three constituents stayed together or that their original
order survived.

### Precision and limits

The [tests](test_coincidence.py) use integer leading minors on the
[36 settings](../row_13/escape.md#how-36-binary-frequencies-suffice)
per recorded mean in units of 10⁻¹⁰. Each bank records pass frequency then
six signed means. For either three-column class, absolute error ε per
setting costs at most (1+4√2)ε on a mean. Summing up to five shells
multiplies this bound by at most five. At ε = 10⁻⁶ including rounding and
calibration this preserves all cited definite signs and the two primary
class floors. A measured upper bound ε on each of the three wrong
basis rates bounds any wrong-class probability by 3ε by positivity.

For an ideal projector made with a perturbed B, an operator error η in B
below .000035 bounds the change of projector by η/.000035. Indeed the
new null unit vector has residual at most η against the original columns,
and dividing by the original smallest singular value bounds its projection
onto them. Each word contributes at most that error times its probability
to the acceptance rate and twice that to an individual signed shell mean.
The simulation assumes calibrated rays. No achieved measurement precision
or formal enclosure of propagation error is claimed.

This couples class identification and a measured profile on a finite
release. It supplies neither a persistent neutron or proton assignment
nor a conserved breakup threshold or a mass ordering.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
.venv/bin/python -B -W error -m "$m.coincidence" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_coincidence" "$m.test_centre"
~~~

Omit `--mounted` to replay the deposited inputs.
