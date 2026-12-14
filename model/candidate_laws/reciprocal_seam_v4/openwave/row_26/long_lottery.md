# How long must the observers wait to pool a chosen spatial profile?

**A positive lottery of first replies recovers either of two centre-weighted scores.** The latest launch must be at least age 74 or 39 respectively. Both bounds are attained. Each message still takes only two visits. The wait selects when to send on a fresh, undisturbed copy.

[Exact weights and exclusions](long_lottery.json) · [Proof checks and three simulated launches](test_long_lottery.py) · [Short lottery](reply_design.md) · [Local scores](source_transport.md)

## 2a · One binary rate for each chosen profile

Use the same [Level 4 path and exterior](shared_relays.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. This is a simulated follow-up. In order 291–290–481–483–480 let q be the five local action scores at an A origin and W = w·q. For illustration, the two w sample R²−r² at r = −2,−1,0,1,2 for R = 2 or 3. The weights are supplied. No spatial ruler is assumed by the experiment.

| w | S | Latest launch | Latest answer | Number of settings used |
|---|---:|---:|---:|---:|
| 0,3,4,3,0 | 30 | 74 | 76 | 30 |
| 5,8,9,8,5 | 95 | 39 | 41 | 30 |

For each row [n,j,a] of the chosen profile's `settings`, select that setting with probability a/(D S), where D is its profile's `denominator` and S = w·(2,3,3,3,2). Allow n continuing records per holder including waits. Use path j = 0,1,2 for left, middle, right. The endpoint with the next active contact sends. Keep both simultaneous contacts. Use the [first-reply comparison](first_replies.md) of a random tag against an independent uniform blank. Let t,b be the two pooled match frequencies over independent trials with the same lottery. Keep all outcomes. For **any** input of five colours,

    4(t−b) − 1/3 = W/S,       C = (3/2)(t−b) = (1+3W/S)/8.

No label for the selected setting is needed at readout. If each pooled frequency has absolute error ε then W/S costs at most 8ε. The weight tables can be sampled as integers. A change of total variation δ in the common lottery contributes at most δ to W/S because every individual inferred odd probability lies in [0,1].

## Proof of both horizon bounds

At each start n and path j write Pₙⱼ for the operator of the inferred odd probability from the [tag identity](test_first_replies.py). Start from the receiving link's odd projector and pull it back through the receiver's other visit if present, then through all undisturbed visits. Pₙ₊₂,ⱼ is Pₙⱼ pulled back through BA. The exact check stores real and imaginary integer columns for 4ⁿ⁺¹ Pₙⱼ and for 2q. Each single-contact pull uses (I+i swap)/√2 up to scalar phase. The code verifies

    Σ a Pₙⱼ = D W,         a > 0,       Σ a = D S.

Permutations conserve the numbers of each colour. All count sectors up to relabelling are tested, including all matrix entries in each sector. This covers coherent inputs. Numerical linear programming located candidate supports, then rational linear solves supplied the integer weights. Only integer identities carry the proof.

For the lower bounds restrict to the ten permutations of 11122 in lexicographic order. Flatten the real then imaginary parts of an operator, each in row order. Apply the signed linear functional in `separator_entries` by summing each zero-based entry times its indicated coefficient. It is strictly positive on **every** Pₙⱼ before the stated latest launch and strictly negative on W. Positive scaling of a column does not affect this test. Thus a nonnegative combination of earlier replies is impossible. A constant correction vanishes by evaluation on the symmetric ray. This argument concerns a single positive pool of these three path readings required to work on all inputs. Signed combinations, additional instruments, restricted input families and bounds on the number of settings are separate questions.

## Independent check on the travelling difference

Repeat the lottery from offsets 0 through 4 of the [coherent minus and plus preparations](source_transport.md). Reflect the paths from a B origin. The test propagates the twelve tag settings and both arms independently of the integer proof. The difference C(minus) − C(plus) is

| Profile | Offset 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| First | 0 | .030 | .040 | .030 | 0 |
| Second | .015789 | .025263 | .028421 | .025263 | .015789 |

The predicted difference is 0.3 wᵣ/S at offset r because the score difference .8 travels from right to left. The marked preparation gives the midpoint. This checks that the lottery recovers the score at its origin despite the later exposure. These weighted scores can change with origin. They are distinct from the conserved unweighted total. The comparison establishes no proper radius, stress identification or area response.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_long_lottery"
~~~
