# Can a single public history give a positive local norm?

[Fold](../README.md) · [Plan](LOCAL_PLAN.md) · [Service](local.py) · [Counts](local.json) · [Checks](test_local.py)

**2a · Observer measurements.** Yes. On the [response cone](CONE.md) even a fully specified sign history can leave the local tip in the interior. This happens when another role still holds part of the comparison. Two different measurements read the norm. Resolving the other role can remove one signal while preserving the original local averages.

**2b · Shared events.** At the seam (6,0), homes 2 and 3 or 10 and 13 receive the same answers as all other homes. A and B here denote roles at that desk. The service supplies their preparation and questions. A physical interval, an independent clock and the final law remain open.

## A sign kept in full

Start both roles on X, ask the parity of Z on A with $d=(w,0,u)$ on B, and retain the result $s$. Both signs are fair. For either sign, A alone has means $(0,0,sw)$. The transverse questions anticommute with the parity. Multiplying the Z question by the parity leaves the question $d$ on B, whose original mean was $w$. These facts follow from [Fold's sharp comparison rule](../QUANTUM.md). Correct the frame by a half turn about X when $s$ is negative. The normalized form $J$ is $1-w^2=u^2$. No sign has been set aside.

Three experiments now use fresh preparations.

1. Read Z on A and multiply the answer by $s$. Its mean is $w$.
2. Ask X on A times $c=(u,0,-w)$ on B. Both factors are transverse. Their product commutes with the original parity. Multiplying the two parities gives minus YY with initial mean zero. Thus this second comparison retains its initial mean $u$ on **each** branch.
3. Prepare another disjoint pair with sign $s'$. On the two A roles ask XX then ZZ. Count negative XX and negative corrected ZZ, where the correction is $ss'$. The [joint detector](PAIRS.md) gives probability $(1-w^2)/4$ on **each** pair of preparation signs.

In particular the square of the second mean predicts four times the third fraction. The [branch checks](test_local.py) condition on every prefix. The experimental table averages all releases.

## What changes under an extra reading?

Insert a sharp reading of $d$ on B, with sign $b$. Now the subsequent Z sign on A must equal $sb$. At a given $s,b$ its norm $J$ is zero. Summing over $b$ recovers the original local mean. The extra reading anticommutes with the second comparison, making that comparison fair. This distinguishes a coherent joint preparation from a mixture which retains only the local signs. There is no unique duration in the local mean alone.

| Homes | $w$ | Local | Joint | Extra then local | Extra then joint | Two-copy fraction |
|---:|---:|---:|---:|---:|---:|---:|
| 20 | 0 | −0.0088 | 1 | 0.0264 | −0.0244 | 0.2407 |
| 20 | 0.6 | 0.5664 | 0.7734 | 0.5703 | 0.0234 | 0.1509 |
| 20 | 0.8 | 0.7832 | 0.5957 | 0.8174 | −0.0156 | 0.0913 |
| 20 | 1 | 1 | −0.0322 | 1 | 0.0195 | 0 |
| 80 | 0 | 0.0127 | 1 | −0.0166 | 0.0273 | 0.2588 |
| 80 | 0.6 | 0.5898 | 0.7529 | 0.5615 | −0.0400 | 0.1616 |
| 80 | 0.8 | 0.7881 | 0.6084 | 0.7852 | −0.0078 | 0.0835 |
| 80 | 1 | 1 | −0.0234 | 1 | 0.0283 | 0 |

All 40 intervals cover prediction. At 2,048 releases per entry the simultaneous radii are below 0.094 for the signs and 0.047 for the fractions under independent ideal proposals. At all three interior preparations both detectors separate the signal from zero and the joint intervals separate the interrupted arm from the ordinary one. The control at the boundary produced no two-copy event.

The receipt gives counts in the displayed order. Within a test the full sign words are lexicographic, minus first. Each digest hashes the ordered hashes of groups of 128 binary release digests. The first release per group is repeated with reversed service.

~~~sh
python -m model.candidate_laws.fold.transfer.local --workers 4
python -m pytest -q model/candidate_laws/fold/transfer/test_local.py
~~~
