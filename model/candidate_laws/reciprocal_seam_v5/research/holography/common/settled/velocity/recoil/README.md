# Motion and recoil of a negative mark

**On the 96-home velocity line, the negative mark can travel as
far as the neutral one.** With vacancies and initially zero fields
the mean reaches 1.12 homes. Changing only the electric preparation
brings it to 39.91. With an equal cost on both sides of every
exchange the mean reaches 42.70. In that case the full distribution
of the mark agrees exactly with the neutral control at every stop.
The changing electric readings distinguish the two launches.
Starting with zero fields, a [strict repair and two measured
transfers](PREPARATION.md) produce that preparation on 12.06%
of attempts on the long line. The one-pass archive lacks the
needed magnitude-two fields on the sampled contacts.

**The long-wave measurement belongs to the release.** Four lengths
give a quadratic kinetic coefficient tending to 1/2 on the contact
clock. A parked reference and a separate exchange measurement
check the reading. On each of two twelve-home lines five frequencies
exclude a single exact relativistic dispersion over that band. The
readings leave the common rest energy undetermined.

**A [negative among neutral singles](gap/README.md) shows a
frequency gap.** A separate charge clock, five standing waves
and a response near the far boundary test the reading. Changing
the field at fixed charge changes the gap. The comparison
measures the effect of the prepared medium on the release.

[Openings and plan](PLAN.md) · [Proof for every priority order](SPECTRUM.md) · [Readers and uncertainties](READERS.md)

## Which observers compare which records?

Use the [seven receiver journals](../../relay/README.md#records-before-the-experiment)
at Level 202 World fork 204, shot 0, job `20261216-v5-r13952-02`,
seed 2026120202. The [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json)
has SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The [twelve origins](../../returns/README.md) run from 1600534558 to
1600534774. With each receiver omitted in turn, the other six
recover all eleven of its relative receipt delays. The fixed line
was selected for agreement in earlier work. This checks the
reconstruction on it. It gives no independent discovery rate on
unselected origins.

For the longer arms use the first 12, 24, 48 or 96 homes of
the [Level 4 velocity line](../README.md) from 3584 to 1024,
seed 2026120113. The [registration](line.py) verifies the archived
line and the sealed priorities. At both openings all subsequent
stocks and fields are prepared on fresh replicas. The exterior
is fixed during release. The archive supplies no later particle
detections for these trials.

P comprises the homes. Each counts its own records including
waits from the launch. Q uses the contacts and the launch home.
Each contact counts its own services. The panels compare at the
ends of complete lists. Journal range in contacts gives the
one-dimensional ruler. No comparison of proper durations between
the two spheres enters.

## What changes the velocity?

Release from 3584 with one sharp tag. Use the original services
5 through 43 of Q, which are counts 25 through 215 of P. The
[terminal readings](signals.json) give these means and slopes.
All final means have sampling radius below 0.067. The slope
radii are below 0.00019 for P and 0.00095 for Q.

| Tag, background, initial outward fields | Final mean on P | Homes per P count | Homes per Q service |
|---|---:|---:|---:|
| 4, vacancies, 0 | 42.697 | 0.189015 | 0.945046 |
| 5, vacancies, 0 | 1.119 | 0.000121 | 0.000594 |
| 5, vacancies, −1 and −2 alternating | 39.910 | 0.175957 | 0.879793 |
| 5, positive 1s, −2 | 42.699 | 0.189021 | 0.945039 |
| 5, positive 3s, −2 | 42.698 | 0.189017 | 0.945136 |
| 5, positive 1s, −1 | 1.158 | 0.000298 | 0.001474 |

For the first negative launch each crossing to the right raises
the squared link reading by nine. The alternating preparation
adds three then subtracts three. In the equal-price background
each crossed link changes from −2 to +2. The contact can read
the crossing without assigning a trajectory to a single trial.
A change of the starting fields changes the boundary account.
These experiments give the effect of a controlled preparation.
They leave open how often it occurs in released material.

## Three measurements on the balanced launches

Let Ω be the lowest positive phase difference in radians per
Q service. At spatial wave number k the reported kinetic
coefficient is k²/(2Ω). The [first reader](reader.py) uses
only terminal positions to determine the frequency and the
standing wave number. Every position table predicts the
independent contact and changed-link questions within the
joint bounds. Reversing the launch or replacing the priorities
by two alternating sets preserves the frequency on Q. The
number of P counts per Q service changes with the order.

| Line | P counts per Q service | Ω from positions | Kinetic coefficient from positions |
|---|---:|---:|---:|
| Level 202, 12 homes | 4 | [0.067032, 0.067044] | [0.51115, 0.51124] |
| Level 4, 12 homes | 4 | [0.067031, 0.067044] | [0.51115, 0.51125] |
| Level 4, 24 homes | 5 | [0.017032, 0.017043] | [0.50269, 0.50301] |
| Level 4, 48 homes | 5 | [0.004272, 0.004283] | [0.50010, 0.50135] |
| Level 4, 96 homes | 5 | [0.001065, 0.001076] | [0.49769, 0.50274] |

The [two additional meters](meters.json) compare against the
same mark parked beside the source and against the price of
individual exchanges. At Level 202 they give [0.067035, 0.067040]
and [0.067018, 0.067057] for Ω respectively. At 96 homes they
give [0.00107030, 0.00107077] and [0.000920, 0.001226].
The price inference uses the derivative of the phase with
respect to exchange strength. Equating the integrated action
itself to the phase fails at every tested length. The long
delay retains a contrast of 1/n against the parked arm on
n homes. Recording the arm removes it.

## Can one rest frequency account for the differences?

On each twelve-home opening compare [five spatial modes](bands.json)
against the parked mark. If the measured differences were
Ω = √(M²+c²k²) − M for one rest frequency M and speed c, then
k²/Ω = 2M/c² + Ω/c². Thus the slope against Ω has to be the
same for every pair. The two independent openings both give

| Pair of modes | Slope interval enclosing both experiments |
|---|---:|
| 1 and 2 | [0.33713, 0.33722] |
| 1 and 3 | [0.34101, 0.34104] |
| 1 and 4 | [0.34658, 0.34660] |
| 1 and 5 | [0.35422, 0.35426] |

The [decoder](bands.py) checks withheld odd stops and even
cancellations. The [controls](test_meters.py) admit a synthetic
common rest frequency and reject changed held readings. A
constant change of the ruler or clock rescales every slope
together. The exclusion concerns this exact law for the five
standing modes on these lines. It permits a long-wave
approximation, different preparations and other physical
rulers. The charge contrast and the shared kinetic coefficient
alone do not establish a particle species. Exchange statistics,
spatial spin and stable propagation in three directions remain
separate measurements on the same excitation.

## Replay

Set `OPH_LDC_ROOT` to the [pinned Large Defect Collider](https://github.com/muellerberndt/large-defect-collider/tree/bdc6d678ede93b2f9f143dc8f764bf515510fa3f).
Use Node 22.14 and the repository Python dependencies. The
[adapter](line.mjs) verifies the source digests after line-ending
normalization. In the one-mark sector one active edge at most
can move the mark. A call to the original free gate on that edge
or on an equal pair when idle includes every electric price once.
The [OPH checks](test_line.py) also use the full matching generators.

```sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.velocity.recoil
python -m "$p.experiment" "$OPH_LDC_ROOT"
python -m "$p.meters" "$OPH_LDC_ROOT"
python -m "$p.bands" "$OPH_LDC_ROOT"
python -m "$p.source" "$OPH_LDC_ROOT"
python -m "$p.transfer" "$OPH_LDC_ROOT"
python -m "$p.reader"
python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/velocity/recoil
```

The five experiments compare the receipts. Use `--write`
on an individual experiment to regenerate its grouped counts.
