# How much active work can a charge receiver infer?

**On the registered seven-holder guide, the lowest
stationary whole negative charge costs .141068 ± .000001
radians per continuing write in active work.** A home
frequency bounds the same work on a filtered release.
Independent field and exchange counts give .141067
± .000098. The line is unique within this finite sector.
It supplies no second stationary spin state at that price.

[Design](PLAN.md) · [Position records](POSITIONS.md) ·
[Stationary comparison](STATIONARY.md) · [Replay](experiment.py) ·
[Changing the attachment](GEOMETRY.md) ·
[Interval checks](certificate.py) · [Tests](test_visitor_work.py) ·
[Scalar identities](VisitorWork.lean)

## Which records?

Use [entry 1235](../../../../openwave/row_26/path_volume.md),
Level 202 radius 13952, release `20261203-electric-seams-v1`,
seed 2026120202, shot zero, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
The [priority extract](../../../../openwave/row_26/probe_guide.py)
has SHA-256
`7443c922d9d8fcf5551ec9677c648d51e2c3f8f054916eb5f8b45f6513e63a28`
on its compact integer encoding. The runs here are simulated
follow-ups on the registration. Each holder counts continuing
writes, including waits, from its own matched release.
One period serves (45,3X), (56,23), (34,12) in that order.

| Holder | 1 | 2 | 3 | 4 | 5 | 6 | X |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Address | 1370901816 | 1370901768 | 1370899716 | 1370899719 | 1370899718 | 1370899724 | 1370899760 |

Put three neutral uppers and three vacancies on 1 to 6.
At X compare a lower 5 of charge −3 in thirds with colour
1 of charge +1. The [balanced exterior](../../../../openwave/row_27/visitor_balance.md)
uses X, 1370899763, 1370899762, 1370899774. The three
frozen readings are (−3,−2,−1) or (1,2,3) respectively.
Both use three colours and one lower and pay 14/108 per
write outside the active graph. Start the active links
at zero flux. The [native evolution](../../../../dynamics.py)
fixes their subsequent readings from the charge position.
Keep the exterior frozen.

## Two different uses of the same guide

**Identify the source.** Launch at X with any coherent
or mixed preparation on the 20 neutral words. Pool the
seven terminal positions on fresh copies at different
stops. The colour visitor gives a one-sided test of
[neutral exchange Q](../../../../openwave/row_23/neutral_balance.md)
at 12 writes. The lower can give either sign at that
stop. The complete lower position frequencies through
write 70 determine Q for every such preparation, and
through 69 do not. They also determine how much of
the launch lies on the lowest stationary line. No
stationarity assumption on the neutral preparation enters
this [finite inference](POSITIONS.md).

**Weigh a selected line.** On separate copies prepare a
known coherent neutral sum and apply a supplied filter.
On accepted releases wait a random number of complete
periods without intermediate observations. X asks once
whether the charge is home. Independently, the six links
report exchange signs and the holders compare electric
records on fresh copies. Holder 1 assembles the second
estimate. No frequency of X enters this meter.

| Reading on the filtered lower | Result |
| --- | ---: |
| Accepted fraction before the random wait | .339038 |
| Measured home fraction among successes | .50648 |
| Upper bound on weight outside the lowest line | .00250 |
| Active work inferred from X | [.1410665, .1414962] |
| Active work from field and signs | [.1409695, .1411650] |

The work convention uses the [v4 generator](../../../../SPEC.md)
in radians per continuing write. Multiply by six for
the native work units. The return phase per write on the lowest
line is .117783 in the principal convention. Replacing
it by the active work would give the wrong return phase.
The matched colour has least stationary active work
.019366 ± .000001. The common exterior cancels in
the difference. Neither measurement pays for making
the launch, running the reference or replacing the
parked stocks. Those belong to the controller. A
common additive price is invisible to the position
reader and has a specified zero in the work meter.

The measured cost includes the apparatus that confines
the charge. This guide gives no transfer to a free
excitation, exchange of two such excitations or laboratory
mass. The readings leave the electron identification open.

On the same six holders, moving the spoke from 3 to 2
lowers the least active work to .127542 ± .000001.
The colour cost moves the other way. The [home test](GEOMETRY.md)
distinguishes the two attachment classes and predicts
the colour return on all twelve registrations. A guide
with six vacancies reproduces these uniform launch
records and both least prices.

On both placements at 1235 the [impulse test](IMPULSE.md)
excludes interpreting the active prices as inverse
responses to a common three-direction phase control.
At 3, some direction gives a colour to lower response
ratio below 2.08 where that interpretation needs over
7.28. This is a calculation on supplied stationary rays.

## Replay

From the repository root with the [model test dependencies](../../../../../../requirements-tests.txt)
including python-flint 0.9.0

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 SYMPY_GROUND_TYPES=python
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.visitor_work
python -B -W error -m "$m.experiment" --audit
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m"
```

The replay emits the terminal coefficients and counts.
Omitting `--audit` skips the interval proofs.
