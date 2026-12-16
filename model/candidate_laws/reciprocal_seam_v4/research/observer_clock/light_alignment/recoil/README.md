# Can one frequency explain the charge response?

**A sign applied at the tip of a paid charge excites at
least two energy ranges.** The result survives halving
the exchange rate. In a control that moves the static
field but cancels every transverse disturbance, all of
the inelastic response is at one frequency. Thus a single
energy read from charge motion would discard a measured
distinction in this model.

[Design and prior inspection](PLAN.md) · [Proof](RECOIL.md) ·
[Price and swap test](response.py) · [Independent field test](bands.py) ·
[Three tags](tags.py) · [Controls](test_recoil.py)

## Which reports determine the spectrum?

Use the [balanced contacts](../mobile/README.md) at 1207–1204
and 1197–1189 on Level 4 of `20261203-electric-seams-v1`,
seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The original partner stays at the other root. The first
contact moves a lower, the second a dual. Retain the
transported label in its calibrated frame. The continuous
action, matched intervals, static controller and collective
work switch are supplied. Work is in radians per matched
count. Each receiver counts its own appointments, including
waits. These are fresh simulations on the registered chart.

At each root use the two static activation experiments
with controlled bias 0 and 1/432. On other copies count
negative outcomes of the transported exchange. The
[response calculation](response.py) gives the following
lower limits on spectral probabilities after a local sign.
At most one percent joint sampling error is allowed in
the two simulated swap counts. The price intervals allow
for imperfect static compensation.

| Root | Mean frequency at least | Mean inverse at least | Positive below 1.35 | Above 1.45 |
| --- | ---: | ---: | ---: | ---: |
| 1207 | 1.56726 | .64185 | .0000185 | .553 |
| 1197 | 1.56722 | .64164 | .0000083 | .551 |

The product of the first two bounds exceeds one at both
contacts. This excludes a single line even if its frequency
is chosen after seeing the results.

## What happens at a different rate?

Park the opposite charge at 12 and 18 in turn. Use
[held receipts](../mobile/READOUT.md) to balance each
new contact. Calculate the spectral weights by two
different functions of the full generator. The table
gives rounded lower bounds valid for either parking site.
The low column discards any possible return to the
initial line without payment.

| Root | Exchange rate | Positive below 1.35 | Above 1.45 |
| --- | --- | ---: | ---: |
| 1207 | π/4 | .000411 | .0000022 |
| 1197 | π/4 | .000393 | .0000020 |
| 1207 | π/8 | .000967 | .0000030 |
| 1197 | π/8 | .000912 | .0000030 |

On a single link, cancelling the transverse write leaves
the oscillator vacuum common to both ends. At exact balance
the ground vector has equal position amplitudes. Reversing
one sign gives the other exchange eigenvector, of price
2g. At half rate that control gives **zero** above 1.45.
The full calculation predicts a refusal in the high test
with probability at least three in a million. On five
million fresh attempts the chance of no refusal is at most
exp(−15). These are bounds, with no five-million-shot run.
The two tests of spectral weights need not give the same
lower limit. They use different inequalities.

## Does changing the preparation change signal timing?

Apply the [three-tag comparison](../../../../openwave/row_26/port_tags.md)
on fresh copies with each of the two new partners. Stop
exchange and read the outer ports, oriented by increasing
addresses. Use the root, ideally balanced line or tip. At
the two held endpoints the initial field means are
their static gradients. On the balanced line the gradient
mean is their average by symmetry. Its moving field mean
vanishes since stationarity gives ⟨bₘ+sₘ⟩ = 0 on each
oscillator. The ideal balanced input here is a timing
control. Any common initial background cancels in the
signed differences.

The root sends two independent flux tags at marks zero
and one. The tip sends a third at zero. Retain all eight
sign choices. Compare the signed means on the opposite
port through the third mark. If D is the observed curl
matrix times inverse face areas times its transpose,
the first three coefficients are entries of D/3,
2D/3−D²/27 and D−4D²/27+D³/243. The code checks them by
rational contractions and separately advances the shears.

| Root port | Tip port | First response | Coefficient |
| --- | --- | ---: | ---: |
| 1205–1207 | 1172–1204 | 2 | −2/135 |
| 1194–1197 | 1189–1191 | 2 | 2/81 |

The second tag arrives at three. The reverse arrives at
two. Each coefficient must be measured to better than
.005 absolute error for the specified threshold. Using
the earlier display control, the two readings give a
clock ratio of 2/3 and a half trip of six root display
units. A five percent faster tip clock gives 7/10 with
the same half trip. The unsigned reading at the second
mark changes by more than .4 between the two held
preparations at each contact. The response times stay
fixed. The control checks the clock correspondence on
stopped copies. It gives no travel metric on a moving
charge and no evidence that one of the returned prices
is an electron rest energy.

## Reproduce

From the repository root in a POSIX shell

```sh
export OPENBLAS_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.recoil
python -B -m "$m.response"
python -B -m "$m.bands"
python -B -m "$m.tags"
python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m"
```
