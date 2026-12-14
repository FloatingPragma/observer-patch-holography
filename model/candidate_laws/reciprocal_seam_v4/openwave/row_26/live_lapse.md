# Can the same five holders time two transmissions?

**Yes. All six directions across adjacent triples keep the same separation between statistical arrivals as between sends.** The second tag beats its blank by more than .037 in probability for every even separation D ≥ 4. This averages over both recorded first answers. There is no separate guarantee conditional on a first miss.

[Receipt](live_lapse.json) · [Calculation](live_lapse.py) · [Checks](test_live_lapse.py) · [Shared releases](shared_relays.md)

## 2a · Measurements

Each row uses fresh copies of the same [five-holder preparation](overlap_reference.md). The Level 1 path 12–16–0–4–8 is a held-exterior extension. Its last two edges are not global bridges. The registered Level 4 path 291–290–481–483–480 has the same colour operation on all five. The linked releases give the wiring, pins and exterior. Every exchange stays live. Only common electric phases drop out. Each holder counts its own continuing records from release, including waits. These long trials are simulated with supplied alignment and horizon.

Send at 0 and D = 536,870,912. Replace only the sender's colour by a fresh random one of the [twelve rays](live_echo.md). At the first possible reception test the corresponding projector and keep both answers. Continue on those same five. Repeat with an independent second tag. Compare with uniform replacement on the tested send. Check earlier bins on separate trials. The blank gives 1/3 and earlier contrasts vanish by contact order. No reply is sent.

| Level 1 sender → receiver | Lag | First match | Second match | Second if first test omitted |
|---|---:|---:|---:|---:|
| 12 → 0 | 2 | .472636 | .492031 | .491980 |
| 16 → 4 | 3 | .417058 | .428193 | .431506 |
| 0 → 12 | 3 | .417058 | .420535 | .423104 |
| 0 → 8 | 2 | .472636 | .481877 | .480861 |
| 4 → 16 | 2 | .472636 | .494101 | .495965 |
| 8 → 0 | 3 | .472636 | .492031 | .491980 |

The table gives reference probabilities. The receipt also gives the uniform comparison and both contributions to every second read. Interpolate the **joint** probabilities linearly for the 1% change. At 0 → 12 the changed second match is about .420518. The first measurement changes the reference probability by over .0025. The long replay uses repeated squaring, with a separate forward check on that direction to 10⁻⁶. These probabilities assume the specified ensemble and are not single-shot arrival times.

## A bound without long propagation

Let Y average over first rays and both first outcomes. For ray X and first arrival distribution W, its contribution before averaging is PWP + (I−P)W(I−P), where P tests X at the receiver. Let E be the [prompt match minus blank](live_echo.md) for the second independent tag, lifted with identity on its sender. For the remaining unitary flight R, put μ = tr(E)/243. Cauchy–Schwarz gives

    tr(E R Y R†) ≥ μ − √[(tr(E²) − 243μ²)(tr(Y²) − 1/243)].

The two-visit E has minimum at least 1/12 on every input by the integer quadratic in the linked calculation. At three visits the exact trace pairs in the receipt and tr(Y²) ≤ .00481 imply a floor above .037 by rational arithmetic. The purity bound is a short numerical preparation check. All computed values are below .004799, allowing 10⁻⁶ absolute uncertainty. Convexity gives the same bound for every mixture. Two independent repetitions with a whole-register swap could test this purity separately. The bound needs no estimate of the long power R. Forgetting the first setting in this average requires independent second choices and no feedback.

The preparation matters. For 0 → 12 the three-visit effect vanishes on unsent colours 1121 in path order, and is negative on the normalized difference of 1121 and 1211. Alternatively launch just before the first inward contact each time. That [shifted protocol](live_prompt.md) has the all-input two-visit bound even in the reverse direction. Its absolute appointment changes.

## 2b · Conditional comparison of clocks

Use the [paired lapse assumptions](../row_27/paired_lapse.md) separately on each directed pair. With uniform proper ticks, fixed but unknown sender-to-receiver tick ratio g across preparations, static lapse ratio z = N(receiver)/N(sender), known send boundaries, physical arrivals within the detected bins and total latency drift at most eight receiver ticks per run, |D(gz−1)| < 9. Thus the relative lapse increase between preparations is below 18/(D−9) < 3.353 × 10⁻⁸. The delay and clock assumptions include the apparatus and its disturbance. The experiment establishes common timing opportunities. It supplies neither proper tick calibration nor the identification of an optical path, radius or gravitational source.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.live_lapse"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_live_lapse"
~~~
