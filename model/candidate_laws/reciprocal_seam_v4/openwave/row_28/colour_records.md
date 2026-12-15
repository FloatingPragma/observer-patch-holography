# Which six-observer experiments transfer to Level 202?

**The three-colour source and its pressure comparisons transfer exactly to 47 disjoint groups on the recorded guide, with the specified preparations.** The same apparatus also makes it possible to test a proposed horizon dictionary. When one of six letters is lost and each group has two of each colour, a sharp encoder can send just one message without risk of error. A coherent encoder can send 90. The area and wiring have not changed between the two experiments.

[Exact checks and v4 recomputation](test_colour_records.py) · [Guide and positions](relay_capacity.json) · [Binary comparison](relay_capacity.md) · [Horizon premises](census.md)

## 2a · Follow the same local measurements

Use the [Level 202 route](../slice202/guide_alias.md), radius 13,952, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Use the 47 starts from the binary test. At guide index 22 the six address offsets, in order, are

    1372059811  1372059810  1372059857  1372059868  1372059871  1372059869

The five priorities are 23,21,25,4,5. Within every group, number holders 0 through 5 locally. Count continuing records from the agreed release, waits included. Only the five internal edges are enrolled. The recorded route supplies the contact priorities. These are simulated follow-ups. The releases are separate from the primary journal and from observer 0's own 13,952 intervals.

Supply one stock of colour 1, 2 or 3 at each site. The exterior can be closed on this same route. Put two parked lowers immediately before each group, except at start 1350 where both go immediately after it. Leave other places vacant. The 94 parked positions and 282 enrolled positions are disjoint. Summing the charges along the route from zero gives final flux zero. Internal readings for the 46 ordinary groups are −5,−4,−3,−2,−1 in thirds. The remaining group gives 1,2,3,4,5. Each matching therefore has the same electric term 55/108 across all words on a group. Keep the exterior fixed during the comparison.

The registered visit order on each group is A on 12,34 then B on 01,23,45. Removing the common electric phase, the two operators coincide with those on the [Level 4 colour guide](../row_26/six_radii.md). The check reconstructs the two layer matrices from the registered sector generator on all 28 inventories, **every one of the 729 input columns**, and checks the priority and flux conditions at all 47 starts. Thus the equality holds on superpositions and correlated inputs, including successive local operations with the same instruments. It does not transfer other stock sectors, work against a changing exterior, the physical scales or the cosmological interpretation.

**A concrete comparison.** Supply the [correlated preparation](../row_26/joint_regions.md) and the [shared pointers](../row_19/shared_pointer.md) at the second and fourth offsets. At the first group those are 1372059810 and 1372059868. The third holder 1372059857 and the fourth have identical initial match frequencies on the two protocols. After A they differ by −.006678082. The local score at the third holder differs by +11/146. This uses fresh unfiltered six-party trials. It is an example of the transfer, not an observed cosmological change.

## 2a · A capacity test using the same turns

Separately, choose a fixed inventory **before** the message on each group. Prepare any sharp arrangement of that inventory. After ABA, read all the local colours except the fourth and pool the five answers. Do not send settings, a pointer record or any additional signal to the decoder. The missing colour follows from the agreed inventory, so the output alphabet is the list of distinct arrangements. Combine groups independently during propagation. The sender may correlate the choice of words across groups and use classical randomization.

Multiply each unnormalized amplitude by I+i Swap for each of seven turns. Add coincident alternatives before squaring. Each column of integer weights sums to 128. Let n denote the number of arrangements and L the largest sum of squared integer weights in a column. The [enumeration](test_colour_records.py) computes all columns and compares them with direct v4 propagation.

| Counts up to colour permutation | n | L | nL/128² |
|---|---:|---:|---:|
| 600 | 1 | 16384 | 1 |
| 510 | 6 | 6144 | 2.25 |
| 420 | 15 | 3648 | 3.33984 |
| 411 | 30 | 2496 | 4.57031 |
| 330 | 20 | 5120 | 6.25 |
| 321 | 60 | 2304 | 8.4375 |
| 222 | 90 | 1044 | 5.73486 |

With uniform comparison probabilities Q on each output alphabet the product bound on Σ P²/Q is (135/16)ᵐ for m groups. Convexity extends it to any classical mixture. For M equiprobable messages and normalized decoder probabilities, the [Cauchy–Schwarz argument](relay_capacity.md#exact-code-and-finite-error) gives

    M × success² ≤ (135/16)ᵐ.

At 95% average success this allows fewer than 10ᵐ messages. On the 222 group any two input columns have at least 4/128 common probability mass. Every product support therefore intersects every other one and only one zero-error message is possible for any number of those groups.

**Control.** Allow a different coherent input for each message. Apply the inverse of the ABA map to any desired sharp output in the 222 sector. The exact 90-column calculation checks unitarity there. All 90 words are then readable without error, reaching the output-alphabet ceiling. The encoder uses the measured channel and is supplied. None of this proves that the ordinary release autonomously encodes messages that way.

## 2b · The horizon comparison

Under the proposed assignment of one calibrated area element per place, a group of six would require exp(6 × 1.6309682414/4) between 11.5 and 12 messages for its quarter-area entropy in the stated units. The sharp and coherent results fall on opposite sides of that value. Thus this material channel with the tested sharp launches cannot by itself supply the proposed capacity. The observed wiring alone also cannot impose that value on unrestricted preparations. Identifying a causal horizon and its proper area, fixing the physically accessible register and deriving the expansion seen by late observers remain open. No value of Λ is inferred here.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_28
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_colour_records"
~~~
