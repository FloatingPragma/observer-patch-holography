# Can choosing a different launch visit explain the signal?

**Sometimes it costs exactly one record. Sometimes it reverses a later reading.** Testing both appointments on all six routes still rules out an explanation of the change of preparation by mixing those appointments with arbitrary additional delays. If both records can be freely delayed, the distinction can disappear.

[Trial](launch_phase.py) · [Receiver contrasts](launch_phase.json) · [Checks](test_launch_phase.py) · [One launch phase](packet_clock.md)

## 2a · Repeat with the other contact first

Use the [verified Level 4 release](../row_26/shared_relays.md) 291–290–481–483–480, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups with supplied [reference and uniform comparisons](../row_26/overlap_reference.md). On every consecutive triple, send both ways on separate trials. Replace the sender's colour with a random calibrated ray or the uniform blank. On fresh terminal copies ask whether the receiver matches the ray. Keep every answer. The signal is tag minus blank probability divided by 2/3. Common rotation symmetry permits one ray. The check uses another basis and retains the blank separately.

At boundary zero the first and third links act next. At boundary one, after an undisturbed visit, the second and fourth links act next. Try both launches. Record elapsed counts from the appointed launch on each receiver's continuing records with supplied alignment. The signal vanishes before elapsed two by contact order. Missing the first inward contact also gives zero at two.

* **291 → 481.** Launching at one instead of zero shifts the entire waveform by one elapsed count. The next visit leaves 291 idle. Its replacement commutes with that visit, and the undisturbed preparation returns after two visits. The same argument applies to the opposite end, 480 → 481, with the appointments reversed.
* **290 → 483.** Launching at zero instead of one exposes the tag to an outward exchange with 291. At the common release boundary six the reference contrast is −.00885 for the early launch and +.06306 for the later one. A one-count shift predicts equality there. Even the first arrival changes from .20895 to .12559.
* **Two extra visits.** Hide a wait of two before launch and count from the original appointment. The undisturbed five return to the same preparation. The signal shifts by exactly two counts. This control is checked directly on both appointments at 290.

## A test with unknown launch choices

Allow a rival to choose either launch and even any of the six directions, mix them with arbitrary nonnegative gains, and delay each contribution by any nonnegative integer. The choice applies to the whole signal. No additive background is available after blank subtraction. The target may also be any mixture of the twelve undelayed signals on the other preparation. In each component independently, allow up to a 3% chance of the two-visit wait above. This includes both programmed waits in the earlier trial.

Multiply consecutive contrasts starting at elapsed **two** by the listed weights and sum. The weights were selected after viewing the signals by linear separation, then rounded and checked. The bounds are for one contribution before rescaling.

| Delayed rival | Weights | Smallest score reaching the window | Largest score on the other preparation |
|---|---|---:|---:|
| Reference | −14, −25, 6, 8, 0, −5, 10 | > .044 | < −.103 |
| Uniform | 16, 0, −12, 0, 1, 0, −6, −2, 1, 7, 24 | > .015 | < −.046 |

The receipt checks 78 and 126 shifted signals respectively. Later arrivals score zero. Linearity preserves the sign for every allowed mixture. For the target it suffices to test wait probabilities zero and .03. Allow .000301 per contrast including rounding, covering .0001 per raw probability. Subtract or add this error times the sum of absolute weights on potentially nonzero samples. The signs survive. This is a resolution requirement for ensemble frequencies.

## 2b · Why a timing reference matters

With **unrestricted** delays on both sides even a nonzero match is possible. Take the two 291 → 481 signals launched at zero. Both are positive from elapsed two through twelve and each list sums to less than three. For each preparation use the other list divided by three as probabilities of delaying the reported signal by zero through ten counts. Put the remaining probability beyond the window. The resulting records agree through twelve by commutativity of convolution. This is an example of processing delay, with a first contrast above .01.

The tests separate a change of the material response from the specified launch and waiting errors when the target timing is controlled. They admit no inference of a proper delay or a change of radius. Unknown signed interference, different detector responses, continuously sampled shifts and a change of tick calibration require separate comparisons.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.launch_phase"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_launch_phase"
~~~
