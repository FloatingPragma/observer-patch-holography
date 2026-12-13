# Can two-port readings check recovery of a private launch?

**At one stopping count, six sharp preparations and sixty coherent pair preparations give the same success probability as a Bell comparison.** A detector that keeps a copy of the six-way label passes every sharp trial at the intended rate. Its Bell probability falls by a factor of six. No joint measurement with a retained reference is needed to expose this loss.

[Calibration](veto_ports.py) · [Channel and control tests](test_veto_ports.py) · [Launch and split controls](veto.md) · [Charge-only identification](triple_charge.md)

## Which records to compare

Use the [twelve holders and six signed launches](escape.md#one-launch-and-one-release) on the same isolated guide as the split comparison. Each trial starts fresh. Choose a stopping count on the holders' aligned continuing records. Withhold it from the fixed receiver. A separate verifier knows the count and checks the corresponding six output slots. Count every miss in the denominator. Use the same receiver on all settings.

1. For each sharp launch i measure the probability of **any** success, including a wrong count. Average these six rates to get p. Also measure dᵢ, the probability of success in the correct slot for label i and the chosen count.
2. For every i < j and z = 1 or i (the imaginary unit), prepare the two signs s = ±1 of (|i⟩ + s z |j⟩)/√2. At the correct count slot measure the two signs t of the corresponding output pair in the same basis. Write Pₛₜ for the probability per attempted preparation s of success in output t, including the requirement of the correct count. Set Cᵢⱼ(z) = P₊₊ − P₊₋ − P₋₊ + P₋₋.

The Bell success probability q, including recovery and the correct count, is

    q = [Σᵢ dᵢ + ½ Σᵢ<ⱼ (Cᵢⱼ(1) + Cᵢⱼ(i))] / 36.

These settings require calibrated relative phases in each prepared pair and the matching output, including the electric writes. No copy of the label or class may survive if the receiver is to preserve coherence across it. The [charge-resolved test](triple_charge.md) allows an irreversible charge report and claims less. The controls here test a supplied coherent receiver. Free evolution alone provides no implementation of its large contraction. The [checks](test_veto_ports.py) use generated channels and idealized controls. They do not report separate measured port counts from the release.

## Why the comparison works

Let Kᵣ describe each success amplitude, with r indexing any unobserved environment records. Include all success slots in Kᵣ. Write Mᵣ for its six rows at the correct count. In one pair trial the amplitude for a given r is

    (Mᵢᵢ + s z Mᵢⱼ + t conjugate(z) Mⱼᵢ + st Mⱼⱼ) / 2.

On summing squared amplitudes with weights st, only the two cross terms between opposite corners survive. Averaging z = 1 and i cancels the term between Mᵢⱼ and Mⱼᵢ, leaving 2 Re[conjugate(Mᵢᵢ) Mⱼⱼ]. Adding the sharp terms gives q = Σᵣ |tr Mᵣ|²/36. This equals the projection probability onto the desired normalized entangled pair if half the input pair had been retained untouched. An unread record of N versus P gives q = p/2 for an otherwise ideal receiver. Recording each label separately gives q = p/6.

Let J insert the input into the correct count slot and cᵣ = tr Mᵣ/6. Stack the successful maps over r. The ideal part cᵣ J has norm √q on every normalized input. Its remainder has squared Frobenius norm

    Σᵣ ‖Kᵣ − cᵣ J‖²_F = 6(p−q).

Consequently √(6(p−q)) bounds the amplitude error on **any** input, including an input entangled with another system. The ideal direction is the corresponding returned input in the correct count slot, with an environment vector independent of that input. This is a bound on the unnormalized comparison.

## Separate split challenges and precision

Use the [first-hit expansion](veto.md). Suppose L separate challenge columns cover the possible first detections and h is their uniform mean success probability with both class outputs counted. Require the same later evolution, calendar and electric writes. The earlier negative measurement must preserve coherence throughout the negative subspace. First-hit input amplitudes have squared norms summing to at most one. The sum of squared output norms over the challenges is Lh. Cauchy–Schwarz therefore bounds their coherent contribution by √(Lh).

A global phase per challenge drops out. The receiver can be checked one age at a time. When two durations differ by an initial fourth matching acting only by a scalar on the split, count the representative once **only if** the same challenge cannot occur twice among possible first hits. Here that matching commutes with the split projector. A first positive answer on it is impossible after an earlier negative answer. The equal-age test excludes a launch in the split. This compression would need review for a different monitor.

If all probabilities have absolute error at most ε, q costs at most (6 + 15 × 2 × 4/2) ε / 36 = 11ε/6. The loss p−q costs at most 17ε/6. On the reported rates a lower bound for survival and return in the correct direction, per original attempt, is the square of the positive part of

    √max(0, q−11ε/6) − √[6(p−q+17ε/6)] − √[L(h+ε)].

For illustration the central split at 128 counts uses L = 97 × 16. At nominal p = q = .0006, h = 0 and ε = 10⁻⁸ the bound exceeds .000405. For 60 specified directions through 48 counts, L = 37 × 60. At nominal p = q = 10⁻⁶, h = 0 and ε = 10⁻¹⁰ it exceeds 2.37 × 10⁻⁷. These are resolution targets at each known stop, assuming a common linear success operation throughout. No sampling precision is claimed. The bound concerns the nominated detector and split subspace.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_veto_ports"
~~~
