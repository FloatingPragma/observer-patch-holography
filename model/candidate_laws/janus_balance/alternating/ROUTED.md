# Can a measured response cross more than one face?

**A signed reply after the opening predicts a fresh product four contacts away.** The forecast was .03446 on a centred comparison. The readings were .03674 on 20 homes and .03414 on 80. The effect attenuates. The same rule loses even the best distinction between two inputs on a sufficiently long continuation with fresh questions.

[Plan](ROUTE_PLAN.md) · [Service](routed.py) · [Readers and audit](route_trial.py) · [Counts](routed.json) · [Tests](test_routed.py) · [Instrument](PROOF.md)

The [endpoint comparison](ELAPSED.md) tests which transfer counts two readings can distinguish. A [further comparison](STOP.md) lets the observer choose when to ask.

The [coupled experiment](PAIRED.md) changes one assumption below. Sharing the first pulses across three routes preserves a comparison across resets. The change is detectable in later products through the choice of questions.

Experimental routed variant of alternating Janus Balance. Janus is the reference candidate and the final law is unknown. This tests a propagation premise of OPH-09 and OPH-11. The matching of the previous experiment has been removed. The active histories travel through ordinary messages.

## 1 · What goes around the sphere

Use every directed contact. On opening send a weak comparison from port 1 in the first orientation. On receipt of a report change its orientation and take the corresponding next or previous gateway in the native cyclic order. Continue the [same memory update](README.md) there. The rule does not look up a destination, range or period.

Why two turns? A routing rule that takes three inputs to three distinct outputs and never returns directly has only two permutations, the two cyclic orders. Moreover if each inlet chooses its own outlet using only its own freely variable record, the sets of possible outlets of different inlets must be disjoint to guarantee no collision. Thus each has only one choice. The shared orientation resolves the choice here. Every home starts with the same orientation. Since each next page takes one earlier page from each neighbour and reverses the orientation, every arriving triple agrees by induction. This is a supplied common initialization. Independent local phases need a new collision rule.

A packet carries the starting port of the current sequence with the orientation of its present comparison, then the magnitude and sign of the preceding excess count. These are two additional signed ports. The receiving home reconstructs the starting orientation from the present orientation and count parity. The request tells it whether this answer was sharp. The remaining fields are the ordinary request, signs, product and destination address. The two charts need magnitudes only up to 11. The header does not encode the origin or route. Opening reports still spread separately by origin, as required for coverage. No later source is inserted into that list.

Each later page reads only previous direct deliveries. Every earlier transfer is continued exactly once. The [settlement argument](README.md#1--what-crosses) still applies. Routing is a permutation on directed contacts with orientation. The [exhaustion](route_trial.py) gives the following periods if that permutation is iterated. These are properties of the finite routing rule. The actual books stop at coverage before a full alternating period.

| Homes | Directed starts | Alternating period | Always positive |
| ---: | ---: | ---: | ---: |
| 20 | 60 | 10 on all | 5 on all |
| 80 | 240 | 20 on all | 5 on 60 and 6 on 180 |

## 2a · Predicting an answer without reading the carried count

Use a sharp reply on the second page as a source. The emitting home reads its signed direction $p$ and sets $X=M\cdot u_p$. On the directed contact $h$ transfers later take $Z_h$ equal to the fresh sign product for a weak comparison and zero for a sharp one. No outcome is discarded based on the later choice.

For an input $v$ a weak comparison has expected product $M\cdot v$. Averaging over its sign leaves this component unchanged in both orientations. A uniform sharp comparison instead leaves one third of it, since the twelve directions have average outer product $I/3$. A sharp comparison is always followed by a weak one. After a weak comparison the independent first pulse selects either type with equal probability.

Thus if $a_h X$ and $b_h X$ denote the expected incoming components including the indicators of weak and sharp respectively, the initial pair is $(1,0)$ and

$$
a_{h+1}=a_h/2+b_h/3,\qquad b_{h+1}=a_h/2,\qquad E[Z_h\mid p]=a_h X.
$$

This gives $a_4=7/24$. The source is eligible on a fair pulse independent of the opening answer. The opening at 1 has component $g=1/\sqrt5$. For a sharp reset, opposite requests give the same squared projection, hence $E[X]=g/3$ and $E[X^2]=d/3$ with $d=(3-2g)/5$. The forecast is

$$
E[(X-g/3)Z_4]=\tfrac7{24}(d/3-g^2/9)=.03446\ldots .
$$

## 2b · Shared paths and observations

The source and its neighbour agree on the source word. The later author and its own neighbour agree on the later word. The reader pairs them by the public contact chart and the specified turns. It uses no hidden trajectory or scheduler value. These are comparisons between the named pairs on each route. There is no claim that a single home has all later pages of the other observers.

For every source the fourth later author lies at contact distance four. The always-positive alternative puts the author at distance one or two. The control queries that other address in the very same books. Only the address selected by the reader changes. The sampling rule reserves disjoint pairs of trajectories before examining the source settings.

| Homes | Sharp sources | Mean $X$ | Centred score | Control sources | Control score |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 9,632 | .15030 ± .02025 | .03674 ± .02527 | 4,832 | .00360 ± .03568 |
| 80 | 15,393 | .15364 ± .01602 | .03414 ± .01999 | 5,891 | .00388 ± .03232 |

All six [planned](ROUTE_PLAN.md) comparisons pass. Both routed intervals exclude zero and the undiminished .11815 forecast. Both control intervals include zero. The intervals overlap, so the two scores are not themselves shown to differ by these bands. The table uses simultaneous 95 percent radii rounded up. The trajectory permutation uses each indexed draw once, with deterministic routing and no feedback from the copies of the opening. This gives independence across trajectories under the ideal ticket assumption. In the control the other endpoint is independent of the selected source. Its product need not have zero mean, which is why the centring matters.

The [receipt](routed.json) stores rows by signed source port in order 0 through 11, with columns for $Z=-1,0,+1$. An independent replay walks each directed start forward, recomputes the signed comparisons from the conditional table, and checks all headers, reported signs, copies and terminal deliveries. Both first bookings agree under all three orders.

## 1 · A limit on this direction

Even if the signed count is carried perfectly, a sharp reply replaces the whole active input. Consider two different active preparations on the same route with the same orientation and next question type, followed by identical policies. Couple their fair trigger pulses and their fresh question axes. At a sharp comparison with unit inputs $v,w$, the probability of needing different replies under optimal coupling is

$$
\tfrac12 E_q |u_q\cdot(v-w)|\ \le\
\max_{|n|=1}\tfrac16\sum_{q\ \mathrm{one\ per\ axis}}|u_q\cdot n|
=\tfrac{1+\sqrt5}{6}.
$$

The last equality follows by maximizing the norm of the signed sum of the six axes over all 64 choices. The [exact check](test_routed.py) finds squared maximum $(1+\sqrt5)^2$. Equivalently the [sign table bound](../DERIVATION.md) gives $6+10/\sqrt5$ for that squared maximum. Once a sharp answer agrees, the next active records agree exactly. In every two comparisons the probability of encountering a sharp answer is at least one half. Consequently after $2m$ comparisons the total variation distance for any later block of fresh outputs is at most

$$
\left(\frac{1+(1+\sqrt5)/6}{2}\right)^m .
$$

This covers a continuation with enough header capacity and no feedback from other paths. It concerns fresh outputs after the block. The old journals, the copies of the opening and the header **on** the resetting comparison may still distinguish the inputs. The bound leaves collective signals, interactions and memories protected across resets open.

There is a second limitation. Different trajectories never interact, even where three of them meet. The relay supplies a finite propagation prediction, but gives no source-dependent deflection, calibrated elapsed time, continuum field or stable particle. A new junction rule must specify which neighbouring disagreement can affect another history and which measured distinction survives its sharp resets.

~~~sh
python -B -m model.candidate_laws.janus_balance.alternating.route_trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/alternating/test_routed.py
~~~
