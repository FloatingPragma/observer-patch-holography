# Does a qubit explain what B can read?

**2a · The choice of measurement matters.** Keep [B’s three signs](README.md) at credits 9,12,…,27 on the bounded 202 preparations with adjacent pairs. The single answers fit a rotating qubit exactly. B can also give all three answers together. Once the description respects how the same trials were pooled, that joint reading rules out the pooled reference’s own modular evolution at **every** dimension. A supplied unitary permutation still fits. This is a finite result about one proposed physical clock.

## One opening bank, six ways to pool it

Let v=(x,y,z) be the three signs measured at credit 9. Each of the eight openings occurs once and gives a different v. Define the pools by the **opening**, using its bits 2,1,16 as signs in that order. Pool (i,a) contains the four openings with sign a at position i. Use equal weights. No detector outcome selects a trial. At credit 9 the observed conditional table is

    p(v | i,a) = 1/4 if v_i=a, otherwise 0.

At each later sample the same table advances by R(x,y,z)=(−y,x,z). The [certificate](certificate.py) checks all labels, individual counts, joint counts and the identities of the mixed preparations. These are finite averages of recorded trials. The experiment supplies the weights.

## What a predictor has to retain

Consider a memory prepared once for a specified input. A fixed reader is queried at one chosen credit, without a copy of the input, a shared preparation flag or further signals. Count all memory it can use. Distinguish three tasks.

| Information required | Minimum Hilbert dimension | Example |
|---|---:|---|
| Six pool names, one sign queried at a time | 2 | Bloch vectors ±eᵢ |
| Six pool names, all three answers jointly | 4 | Four real amplitudes |
| Joint answers and the same pooled mixture on all three partitions | 8 | Keep the three signs |

**One sign.** A sharp answer for either pole of an axis forces two orthogonal supports. In dimension two the effects must be the corresponding rank-one projections. The measured cross probabilities of 1/2 then force three perpendicular Bloch axes, up to choice of frame and conjugation. Rotation about Z by a quarter turn realizes every later marginal. The six inputs span the Hermitian matrices, so these readings fix the one-step channel in that qubit description with fixed measurements. After six credits it reverses X and Y at fixed Z probabilities. For example on the X+ pool, X goes from certainly positive to certainly negative while Z stays half positive. B retains the earlier answers, so this description deliberately discards information.

**Joint answers, if only the pool name is given.** In four dimensions prepare (e₀+a eᵢ)/√2 for axis i=1,2,3. Take the eight effects uᵥuᵥᵀ/8 with uᵥ=(1,x,y,z). They sum to the identity and return (1+a vᵢ)²/16. Advance by diag(1,R). For the lower bound consider the outcomes +++, ++−, +−−, −−− in order. The first effect is nonzero. Each new effect adds a direction to the span of the previous ranges. Respectively Z−, Y− and X− give that outcome positive probability and all earlier outcomes zero. Positivity forces their states to annihilate all the earlier ranges. Hence four dimensions are necessary.

A classical memory given the pool name alone requires six states. The [six marked entries](certificate.py) are positive and each pair has at least one zero cross entry. The nonnegative outer product contributed by one memory state cannot cover two marked entries. Six suffice by storing the pool, permuting its label and drawing uniformly on the indicated face when queried.

## The missing condition in the four-dimensional fit

The two half-pools for **each** axis recombine the very same eight openings. A model using a single encoding of those preparations, with ordinary mixing and no extra label recording which partition we later inspect, must satisfy

    σ = (ρᵢ₊ + ρᵢ₋)/2      for every i.

This is automatic if the model assigns one state to each actual trial type and averages the assignments. The four-dimensional fit instead gives three different mixtures supported on spans of e₀ and eᵢ. Limited agreement of probabilities alone would not justify imposing equality of unobserved states.

**Proof on the support of σ.** Compress the joint effects Eᵥ to that support and sum them over vᵢ=a to get Pᵢₐ. The states ρᵢ₊ and ρᵢ₋ give Pᵢ₊ probability one and zero. Their supports lie in its one and zero eigenspaces and together span the support of σ. Thus the marginal effects are projections there, commute with σ and satisfy ρᵢₐ=2Pᵢₐσ. Each Eᵥ is bounded above by every matching Pᵢₐ. Distinct outcomes differ somewhere, so their ranges are mutually orthogonal. They sum to the identity and are therefore projections, equal to the products of their three matching marginals. All eight have weight 1/8 and commute with σ.

Consequently at least eight dimensions are needed. An eight-label memory realizes the entire table by permutation. In any dimension τᵥ=8Eᵥσ is a normalized state and ρᵢₐ is the equal mixture of the four matching τᵥ. Every further common measurement on these six preparations factors through that mixture, even after a common sequence of operations. This conclusion does not constrain all states or all possible experiments inside a larger apparatus.

**Clock consequence.** If σ itself is the modular reference on this algebra, conjugation by σ raised to any imaginary power fixes every ρᵢₐ and every compressed Eᵥ. No choice of rate or credit spacing changes that prediction. B gives X− at credit 15 on all four X+ openings per bounded panel. This rules out that reference as the sole driver with this fixed detector and no continuing inputs. The argument also works for a larger ambient space if the evolution preserves the support and restricts to this same modular action. A different reference, additional received information or a changing measurement needs a separate test.

## Intervening credits

[Scoring X between groups of three](BETWEEN.md) raises the
minimum dimension of a closed predictor on all 32 openings.
Two proposed clocks with equal minimum energy predict different
answers halfway through a group. The records contain no such
intermediate query.

## Restoring the other openings

Replace mask q by q XOR 12. Across the eight alternatives the entire credit-9 joint table is unchanged, even conditional on the old three signs. Now X at 12 and 15 is (y,x) instead of (−y,−x). B’s earlier triple sign at credit 3 already distinguishes these matched alternatives. The [single-position intervention](README.md) is a stricter control.

Across all 32 individual openings the five signs X₉,Y₉,Z₉,X₁₂,X₁₅ are distinct. A closed predictor required to supply these deterministic answers from the opening alone needs 32 orthogonal supports, since every pair is perfectly distinguished by at least one query. A classical table of the five bits suffices for those queries with the query number supplied. This bound concerns the specified isolated prediction task. Real B continues receiving payments.
