# Does the sign of a volume reading survive a longer survey?

**2a · What the neighbours actually read.** After two repetitions of the
whole contact list, the outside listeners are more likely to have seen
the central tag in the higher-$p$ mixture. By the third repetition they are
less likely. Each mixture's chance of detection increases with time.
Their **difference** changes sign.

**2b · Scope.** This rules out inferring even the direction of a fixed
volume change by applying a common strictly monotone conversion to
these exit counts at arbitrary stopping depths. It leaves open a
specific calibrated duration, a different geometric reading, or a
proof using an independent area and proper-volume comparison.

[Simulation](exit.py) · [Recorded predictions](exit.json) ·
[Checks](test_exit.py) · [Independent interval calculation](test_exit_interval.py)

## Preparation, clocks and reports

Keep the [equal-work, equal-return pair](STRESS.md), its registered
v5 Level 202 opening, the same four field words and the main tree
with contacts 6 and 15 omitted. Job `20261216-v5-r13952-02`,
manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Each home repeats its own list. Observer 0 at 1597151118 has three
active visits per list. Each of the six exterior listeners has one.
The [receipt](exit.json) lists every listener and clock. The region
consists of the nine homes at most two tree contacts from observer 0.
The choice of tree, repeated lists and fixed exterior are supplied.

Put tag 5 among 4s at observer 0. In the extended survey, use fresh
preparations at each of the nine homes in turn, with the corresponding
link readings in the **same** sector. A tag moved with all links reset
would change the question. Each initial all-single arrangement passes
primary unchanged. The archived mixed loads have no such interpretation.

After each list the six exterior holders ask separately if they see 5.
Stop on the first yes from any of the six listeners. They can match
their reports later. All surviving alternatives give identical outside
labels and crossing fluxes. No one has to identify the survivor's
location. As a control let **all** homes write their answers each time.
The complete position histories then agree between the mixtures at
every depth by the [unique-path argument](STRESS.md).

## Predictions and control

Let $V$ be the one-list amplitude table restricted to interior starts
and ends. The cumulative exit probability from $i$ through $n$ lists is
$1-\sum_j |(V^n)_{ji}|^2$. With all positions written at each stop use
the same formula with the entrywise probability table raised to the
$n$th power, without squaring again. Counts include every start.
The nine-start sum has units of effective launch sites. Divide by nine
for a uniformly chosen launch.

| Complete lists | Central probability difference | Nine-start sum difference |
|---:|---:|---:|
| 1 | 0 | 0 |
| 2 | +.000052043 | 0 |
| 3 | −.000020587 | +.000015597 |
| 6 | −.000052895 | −.000010146 |
| 16 | −.000053458 | −.000256250 |

Values are higher-$p$ minus lower-$p$, with $p=\Pr(J=1)$ changing
by $1/32$. Field $B$ is off this tree. The [interval check](test_exit_interval.py)
rebuilds the gates from the registered links and brackets the unscaled
nine-start differences at 3 and 16 within $10^{-13}$. Counting **only**
first detections during list 16 gives a positive nine-start sum difference. Each of
these comparisons refers to simulated probabilities. To resolve the
two- and three-list central signs with measured frequencies, absolute
errors below $10^{-5}$ per rate suffice.

## Why the sum waits

The two compressed maps obey $V_1=D V_0$ up to a common phase. The only
changed contact reverses the sign of the detuning on 790–796. Exterior
796 is a leaf. The surviving amplitude at 790 picks up a phase and
has no later exchange on that list. Thus $D$ is diagonal and differs
from identity only there. The first exit rates agree for each start.

Before that contact the only possible sources at 790 are 790, 1113,
1118 and 1115, all interior. Its incoming row therefore has full norm
on the retained input columns and stays orthogonal to the other rows
on those columns. Incoming 796 has no interior support. The surviving
790 row remains orthogonal after the contact. Consequently $D$ commutes
with $V_0 V_0^\dagger$. Summing the nine distinct launches gives the
same surviving mixture after one list and therefore the same total
survival after two. This cancellation need not hold for a single launch.

From the repository root run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.world
python -B -m "$p.exit"
python -B -m pytest -q -W error -o consider_namespace_packages=true --pyargs "$p.test_exit" "$p.test_exit_interval"
~~~
