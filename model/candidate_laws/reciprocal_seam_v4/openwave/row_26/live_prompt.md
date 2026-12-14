# Which visit should carry the tag?

**All six directions agree when the sender inserts the tag immediately before the intended contact.** Inserting every tag at release depresses two readings. An earlier exchange outside the chosen triple changes the experiment.

[Simulation](live_prompt.py) · [Receipt](live_prompt.json) · [Independent propagation](test_live_prompt.py) · [Shared geometry test](overlapping_balls.md)

## 2a · Measure without isolating the three observers

Use the [verified five holders](shared_relays.md) on Level 4, with the [same preparations](overlap_reference.md) on all four active links. Each holder counts continuing records from release. On separate copies for each directed pair two links apart, replace the sender's colour by one of [twelve random rays](../consensus/volume_response.md) or the uniform blank. Test the chosen ray at the receiver. Keep all trials. Subtract the blank match rate from the tag match rate and divide by 2/3 to give C. As in the [isolated calibration](prompt_balance.md), an error of .0001 per setting gives at most .0003 on C.

Launch at release for A and after one undisturbed A for B. Read two counts later. The shared preparations return after BA, so starting at each earlier even age gives the same result. As a control launch at release in all directions and keep the receiver's appointment fixed.

| Sender → receiver | Launch | Read | Reference C | Uniform C | Reference C launching at zero |
|---|---:|---:|---:|---:|---:|
| 291 → 481 | 0 | 2 | .208954 | .240385 | .208954 |
| 481 → 291 | 1 | 3 | .208954 | .240385 | .125587 |
| 290 → 483 | 1 | 3 | .208954 | .240385 | .125587 |
| 483 → 290 | 0 | 2 | .208954 | .240385 | .208954 |
| 481 → 480 | 0 | 2 | .208954 | .240385 | .208954 |
| 480 → 481 | 1 | 3 | .208954 | .240385 | .208954 |

In the two reduced controls the uniform reading also drops, to .129808. Their senders have an outward contact at A. The third sender due at B, 480, waits at A. The receipt includes a control matching only the launch triples. Its 480 → 481 reading is .207729, distinguishable from .208954.

## Why the corrected timing works

Apply the receiver's possible outward gate before the disjoint sender–relay contact. In the second visit every gate disjoint from the detector contact drops out on tracing the other holders. The [two-gate calculation](../row_27/prompt.md) gives C = (1+3p)/8 where p is the relay–receiver odd probability after that isolated outward gate, or the original probability if absent. The sender reset leaves the remaining marginal in place.

For the reference, the triple consisting of relay, receiver and outward neighbour has the isolated marginal in its current visit order. Its first gate is that outward gate. The remaining visit in its own sweep acts on the pair whose odd probability we want and preserves that sign. Sweep stationarity therefore leaves p unchanged. This holds on the uniform comparison and all their mixtures. The tests evolve the twelve settings directly and check the pair identity on an unrelated complex input.

With the isolated gain unchanged, the sum of gain divided by C in the two directions is .61301115 at the reference and .53285788 on the uniform preparation. This applies to the contact-timed reader on the stated mixtures. Arbitrary five-holder inputs do not inherit an entropy inequality. The [repeat](live_source.md) supplies a separate energy candidate.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.live_prompt"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_live_prompt"
~~~
