# Can first responses certify motion?

**Janus Scatter · Agreement · 2a and 2b.** No. Every first response from the [direct receipt reader](RECEIPT.md) can be predicted by a rival calculation whose individual signals never leave a five- or six-link circuit. This holds for arbitrary openings on the tested charts, including ordinary random ones. The full occupied contact histories distinguish the alternatives. The final law remains open.

[Plan](MOTION_PLAN.md) · [Rival calculation](blind.py) · [Counts](blind.json) · [Checks](test_blind.py)

## What information is lost?

Discard the tags. Keep just the initial occupied slots. In the rival calculation turn every occupied contact back one slot at its author on every transfer. On 20 homes this permutes the 60 slots around twelve circuits of length five. On 80 homes there are twelve circuits of length five and thirty of length six. These are counts from iterating the contact permutation. No region, clock rate or geometric interpretation is needed.

Under the actual service, even occupancy at a home means zero or two occupied inputs. On both, its outgoing occupation agrees with the rival. At a lone arrival they may differ. But the odd arrival has already made a source event for the minimum rule.

More precisely, compare the two lists of odd events. An odd event in one list that is absent in the other requires a different incoming occupation. Trace that difference back one link. At the previous author either the occupations already differed on input or identical inputs gave different outgoing occupations. In the latter case the common occupation was odd. In the former, trace back again. The initial occupations agree, so a common odd event must occur at some earlier step along this path.

Every unmatched event therefore has an earlier common event that can reach it by the same number of links as intervening entries. By the triangle inequality the unmatched event can never improve the minimum count at **any** receiver. The two minima coincide even when no event reaches the receiver before coverage. Together with the [first response implication](RECEIPT.md#the-exact-implication) this proves the claim without any statistical assumption.

The argument applies to other one-link transfers with the same rule on even occupations and the same response reader. No algorithm using only the initial occupancy and first counts can distinguish their choices at lone arrivals. This excludes a proposed use of the counts as evidence for mobile particles. It leaves the range comparison for the supplied apparatus intact.

## Comparison with complete settlements

The [earlier negative result](RECEIPT.md#withhold-every-later-reading) kept the actual tag update but replaced all occupied initial tags by positive ones. The following comparison goes further. It uses no tag at any step. Its forecasts are scored against full Agreement settlements. It is not a second source of simulation evidence.

| Releases | Wrong occupancy bits | Wrong published turns | Wrong first counts |
| --- | ---: | ---: | ---: |
| 20 homes, 120 single launches and empty | 1,080 | 0 | 0 |
| 80 homes, 480 single launches and empty | 10,080 | 36,360 | 0 |
| 80 homes, 256 earlier ordinary | 254,956 | 70,853 | 0 |
| 20 homes, 128 new ordinary | 10,494 | 2,690 | 0 |
| 80 homes, 128 new ordinary | 127,312 | 35,253 | 0 |

An occupancy error changes whether a slot is occupied. A tag error alone does not count. The earlier full-book digests reproduced. The new ordinary releases contributed 12,800 first readings. Each matched both a direct calculation on the rival occupancy and independent minima computed using circuit offsets and distances.

## Can later turns tell the tags apart?

Compare the two launches at each fixed incoming address, this time using the actual service on both. On 20 homes all 60 pairs give identical full turn histories. On 80 homes all 240 pairs agree through publication 10. Only at publication 11 do 180 pairs separate. The other 60 remain tied at coverage.

Under ideal independent draws the initial signed directions are uniform even given the tag. The masks may change, but reversing a probe to set a mask leaves its comparison verdict unchanged. For identical turn histories the directional service thus has the same joint distribution, since the routing permutations and comparison kernels agree. This includes all fresh angular measurements stripped of individual pulses. Additional independent repetitions of that detector cannot separate a tied pair. For a known address drawn uniformly on 80 homes and an equally likely unknown tag, even exact turn histories plus these directions have success at most $(180+60/2)/240=7/8$. The individual sign channel is outside this bound.

## Replay

Set up the [Collider kernel](README.md#replay) and run

~~~sh
python -B -m model.candidate_laws.janus_scatter.alternating.echo.blind "$KERNEL"
~~~

The three errors are in table order. Zero in the first-difference histogram denotes agreement throughout the released books.
