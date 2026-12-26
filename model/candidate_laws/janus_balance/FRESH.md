# Does the signed return survive a fresh question?

**Along the original axis it does. Across three directions it fails.** After two positive signs, the fresh axial mean was .8125 against .8090 predicted by the [repeated comparison](RETURN.md). On the three directions of one face it was .5208 against .7805. Even the best mixture of ordinary signed resets cannot exceed .6315 there.

[Plan](FRESH_PLAN.md) · [Service and readers](fresh.py) · [Counts](fresh.json) · [Tests](test_fresh.py) · [A fixed boost and two turns](CONE.md)

Experimental Janus Balance. Janus is the reference candidate and the final law is unknown. This tests a proposed identification for OPH-04 and OPH-05 and two inputs to a conditional OPH-10 result.

## 1 · Substrate

Each matched pair repeats the two [earlier pages](RETURN.md) with one change. After each comparison both homes receive a fresh, independent uniform request from the ordinary service. They retain the resulting signed direction for the next trial. There is no postselection in the service. The [replay](fresh.py) reconstructs the earlier requests from prior entries, checks the new tickets by [separate arithmetic](audit.py), checks every copy and repeats the first booking in all three orders.

The new request is expressed in a frame picked from the earlier pages. Let $p$ be the responder's signed direction just before that request. In the first reading assign port 0 to $fp$ where $f$ is the [earlier return](RETURN.md). In the control assign port 0 to $p$. In each case port 1 goes to the first ring neighbour of the chosen pole. The frames are supplied reader conventions. Neither uses the new sign or request. Opposite requests are aligned by reversing the new sign.

## 2a · Why the two readings separate

Write $g=1/\sqrt5$. With the first convention the retained direction is $f u_0$ in the reader's frame. If $a_k$ is the mean earlier return given the sum $k$ of the two signs, the fresh axial mean must be $a_k$. On the face $(0,1,5)$ the two other means are both $g a_k$. Thus the face average is $Ua_k$ where $U=(1+2g)/3$. With the control frame it is $U$.

For **any** retained native direction in **any** proper frame fixed before the new request, the largest sum on this face is $1+2g$. At a vertex of the face it is attained. Elsewhere each term is at most $g$. Randomizing the retained port or the frame, even using the entire earlier history, preserves the upper bound. This uses a fresh uniform request, one ordinary signed reset and one sharp comparison. A setting-dependent change of the frame or a new joint detector need not obey it.

The [conditional prediction](return_rule.py) after two positives has contrasts $.809017,.670820,.861803$ on these same axes. Its face mean is $U+g/3$. Thus **no** choice of native reset mixture can give the three predictions together. A changed detector must explain the difference. Asking only along 0 would miss it.

## 2b · What the two observers agree on

Both partners recover identical triples of the earlier sign information and fresh responses from their separate books. There are 384 complete releases with 40 pairs and four trials per pair. The [counts](fresh.json) list negative then positive on each axis, first in the aligned frame and then in the control. The three groups have $k=-2,0,2$ in order. The table gives simultaneous 95 percent radii rounded up.

| Sum | Fresh axis 0 | Fresh face | Control face |
| ---: | ---: | ---: | ---: |
| −2 | .1242 ± .0952 | .1017 ± .0553 | .6527 ± .0551 |
| 0 | 1 ± .0641 | .6361 ± .0371 | .6361 ± .0371 |
| 2 | .8125 ± .0460 | .5208 ± .0263 | .6335 ± .0262 |

The two other [planned](FRESH_PLAN.md) means are .42096 ± .01408 for $t$ in 61,440 trials and .59910 ± .01655 for $t$ after a positive first sign in 44,495 trials. All eleven intervals include the ordinary apparatus predictions. Each aligned trial has the same probabilities for every earlier history under the independent ideal ticket assumption. Given membership in a specified class, the corresponding fresh questions therefore give independent draws for that score. The bounds allow dependence across scores. A pseudorandom replay alone does not establish independence.

For the conditional reconstruction, these last two means would equal $M\cdot M$ and $M\cdot u_5$. Their intervals lie inside the [fixed-boost certificate](CONE.md). The certificate explains which cone would be selected **if** the proposed action preserved a nonzero closed convex pointed cone in both directions. The three-direction failure shows that these two scalar checks cannot establish the action itself. Shared bearings and clock rates remain open.

~~~sh
python -B -m model.candidate_laws.janus_balance.fresh
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_fresh.py
~~~
