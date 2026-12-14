# Low inner rate with unchanged outer rate

**On the Level 4 guide, 290 reports a repeat probability of 2/3 and 483 reports .7260093843.** Both rates persist at every undisturbed A origin. An unread colour measurement at 480 leaves these first two predictions unchanged. One sweep later 483 detects the change, while 290 still reports the same rate.

[Receipt](low_inner.json) · [Exact arithmetic](low_inner.py) · [Native replay](test_low_inner.py)

## Preparation and observation

Use [291–290–481–483–480](contact_clock.md) with the same contact priorities and exterior. The receipt pins the archive and manifest. This is a supplied follow-up preparation. The archive provides the guide.

Select **zero-based row 2** of [the full table](full_branches.json). Its vector is stored in [the binary table](branch_bounds.json) at `witness[2]`. In increasing order of five-bit words of weight two, take the first digit at 291. Digits 0 and 1 represent colours 1 and 2. Use the normalized sweep eigenvector on these ten words with multiplier near −.843319380012 − .537412712258i after removing the common electric phase. This specifies one pure representative. Its outer and inner odd rates are o₂ ≈ .619802031 and i₂ ≈ .178433188.

Prepare this line with probability w = 1/(3o₂) ≈ .5378061325 and otherwise put colour 1 on all five holders. Keep no mixture label. Both branches are stationary under BA. The all-same branch is symmetric with both odd rates zero. Hence o = 1/3, i = i₂/(3o₂) ≈ .0959624627. The weight deliberately matches one reading. Only the inner rate is a prediction after that calibration. Relative to the [reference](stationary_pair.md), both shell means per unit admixture are 48(i−1/3) ≈ −11.39380179.

At counts 0, 2 or 4, let 290 and 483 each read their colour before and after the next A in the same randomly chosen one of the four [calibrated bases](live_source.md). Use fresh trials at each stop with no previous repeat measurements. Each probability r gives odd rate 3−4r. The native test retains all 243 output words including the common electric phase. The two branches and any unread outcomes add incoherently.

| A begins | Repeat at 290, marked | Repeat at 483, marked |
|---:|---:|---:|
| 0 | .6666666667 | .7260093843 |
| 2 | .6666666667 | .7129115088 |
| 4 | .6912442391 | .7290774004 |

The marked control measures the initial colour at 480 in the launch basis and ignores its result. It cannot affect the initial two contacts. At the second A, the preceding B brings that disturbance only as far as 483. The changes clear .013097 at 483 and .024577 at 290 at their respective first detections. Thus matching both initial repeats alone cannot certify stationary preparation.

## Ideal margins

The [binary certificate](branch_bounds.md) isolates the eigenvector. For ε = 10⁻¹¹ its normalized stored column is within ε/(.2−ε) in pure-state trace distance. Both estimates of o₂ exceed .61, where the absolute derivative of 1/(3o₂) is below one. Including the induced weight error at most doubles this distance. Readout, evolution and the unread measurement cannot increase it. The calculation keeps the rounded column and its matching probability in exact integer and rational arithmetic. Each printed probability, including rounding, is within 3×10⁻¹⁰ of its ideal value. Sampling and preparation error require separate allowances. The rates calibrate the contact comparison. No radial size or gravitational strength follows from them alone.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.low_inner"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_low_inner"
~~~
