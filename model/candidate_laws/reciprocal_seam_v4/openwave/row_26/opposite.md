# Does the full guide entropy measure the work of switching?

**On two preparations its first variation vanishes while the measured work changes.** This persists even with a coherent description of all six holders. The same instruments resolve a positive entropy slope on a second variation about the very same reference. This tests one proposed identification of energy with a regional response.

[Raw rates](opposite.json) · [Calculation](opposite.py) · [Tests](test_opposite.py) · [Finite reductions](TwoRoutes.lean) · [Releases and pulses](relay.md)

## Use the same reference for both tests

Use the two [Level 4 arrangements](quiet_stars.md) under the exact [release conditions](relay.md#what-comes-from-the-sphere), including the supplied balanced field. These are simulations, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Prepare a fair classical mixture of the symmetric and alternating sums over the six permutations of colours 1,2,3. Keep the controller, its choice and any pointer outside the guide register. The controller chooses whether to take the [binary record](relay.md#a-one-bit-intervention) after four matched counts.

* In the first experiment the probabilities of recording are 1/2+t on symmetric and 1/2−t on alternating preparations.
* In the control both probabilities are 1/2+t.

At t = 0 they are identical. At all settings let the guide continue with no feedback. The sign-dependent choice in the first experiment is supplied. Keep every outcome. Test t = −1/4, 0, +1/4 on fresh copies.

Before the marked link next becomes active, all intervening operations commute with the question. Hence the mark leaves **every joint sharp placement and electric probability** intact to this stop, including all functions of the face sums. The two pointer alternatives can nevertheless interfere in the odd exchange test of the returning link. At elapsed count 6 on 4182 and count 5 on 4655 that link is the only active contact. On separate copies measure its odd rate o. The entire derivative of the impending price is (π/2) do/dt, since the electric contribution is unchanged. This is the change of work at this switch relative to the preceding generator, which also commutes with the mark.

| Returning link | First experiment o at −1/4 | o at +1/4 | Work slope | Control work slope |
|---|---:|---:|---:|---:|
| 4182–4188 | .491345 | .460317 | −.097478 | +.029505 |
| 4653–4645 | .292421 | .324043 | +.099340 | +.005304 |

The rates are affine in t, so π times the difference of the two reported frequencies gives the price slope in radians per count. Absolute uncertainty .0001 in each rate contributes at most .000629. This does not cover a change in preparation or the cost of the controller.

## An entropy prediction testable on separate copies

Within a pure sign preparation write the two unnormalized branches for yes and no as Y and N. They are orthogonal and have squared lengths p and 1−p, with the same p on either sign by the [first sweep](relay.md#a-one-bit-intervention). Their subsequent evolution preserves these lengths and orthogonality. Global colour permutations commute with every turn and with the bit, so the symmetric and alternating branches remain in orthogonal subspaces. For probability r of recording, averaging over all attempts multiplies the off-diagonal entries of the two-branch density matrix by 1−r. Thus the two eigenvalues contributed by each sign to the fair mixture are

    [1 ± sqrt(1−4v r(2−r))]/4,          v = p(1−p).

The four positive weights stay on fixed support near t = 0. The entropy in nats is minus the sum of each weight times its logarithm. In the first experiment reversing t merely exchanges the blocks' spectra. The slope is exactly zero. The [mixture lemma](TwoRoutes.lean) gives the derivative cancellation and the affine price contrast assuming differentiability and unequal branch slopes. The measured branch slopes and the block structure are separate inputs to that implication.

For the control the entropy slope is v log[(1+D)/(1−D)] / D with D = sqrt(1−3v). This is .308591 on 4182 and .450930 on 4655. One observable check is the [mutual exchange sign](../row_04/mutual_sign.md) of the complete guides on two independently randomized copies with all field writes. On identical settings twice the odd frequency is one minus the purity. At t = ±1/4 the first experiment gives .287620 on 4182 and .314453 on 4655 for either sign. The control gives .273940 and .301300 on 4182, .291016 and .337891 on 4655. The spectrum formula uses the branch argument. A single purity value would not determine a general four-level entropy.

## Which inference fails?

A nonzero fixed gain multiplying the whole-guide entropy slope cannot reproduce the work slope on these variations. The reverse proportionality fails as well. On separate copies, sharp charge and field probabilities have zero slopes through the pre-return stop when the controller and pointer are excluded. Later arrival frequencies can distinguish the interventions. [Retaining the returning pair and its boundary reports](local_entropy.md) gives nonzero entropy slopes and a further independent test. The [finite gravity test](../GRAVITY.md#what-would-suffice-for-gravity) requires the physical region, its proper volume and stress including support work to be identified independently. This test neither supplies nor excludes that construction. In particular a vanishing matter slope here is insufficient to infer stationarity of generalized entropy at fixed volume.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$p.opposite"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_opposite"
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/TwoRoutes.lean)
~~~
