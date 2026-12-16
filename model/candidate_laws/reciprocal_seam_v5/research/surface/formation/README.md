# What charge does a strict v5 contact release?

**The leaves of a prepared tree can predict the work of
the released charge from one ballot order.** Under uniform
double and vacancy placements the strict contact is uniform
over the links, conditional on success. A history where
the two placements miss has its own field cost. The
conditional birth signal is the tree Laplacian divided
by twice the number of links.

[Reserved comparisons](PLAN.md) · [Birth calculation](source.py) ·
[Leaf inference](recovery.py) · [Work readings](work.py) ·
[Production trails](TRAILS.md) · [Motion bound](MOTION.md) ·
[Scalar checks](Formation.lean) · [Tests](test_formation.py)

## Which preparation is common to the observers?

Use the [four guides, receiver lists and source digests](../README.md#what-was-observed-in-the-simulations).
Use the same [fixed exterior](../INVERSE.md#what-is-supplied-and-what-is-inferred)
in each trial. Put a double at a and a vacancy at b with
neutral singles elsewhere. The field extends from the
reference leaf to a. A double carries −3 thirds, the same
as the lower. All n(n−1) ordered choices occur with equal
weight, without interference between preparations. The
registered primary visits each enrolled tree link once.
If the double and the vacancy meet, record a success on
the incoming load tape. Otherwise the double survives.
Keep this outcome and its electric work. Apply the free
release only to successful copies.

Keep the prescribed order for the primary and the
release. Repeat independently under the complemented
ballots. Reversing the ballots can change which inputs
produce an admissible release. Combining the outcomes
for a fixed input without checking this change would
invalidate the two-order test.

## Why the address of the strict visit is uniform

If a and b are fixed, both must follow their unique path
until they meet. An excursion into a branch cannot return
because its link is spent. The two sequences of priorities
must rise in **visit index** towards the last path link.
If either sequence fails this test, success is impossible.
Otherwise every required move and every required refusal
of a side exchange costs one fair bit. With k such choices
the success probability is 2⁻ᵏ. After the strict visit
all loads are one and no further placement changes.
On an adjacent input the two success probabilities for
opposite orders multiply to 2^(2−deg a−deg b).

Cut the tree at any link e. Before e is visited the two
components have no contact. To succeed at e the exceptional
loads must start on opposite sides. In each component
the single exception moves at an incident offer by the
two-by-two averaging matrix. It preserves the sum of
weights over starting positions. In particular the sum
of the probabilities of arriving at the cut endpoint is
one. The independent sides multiply, giving one for each
assignment of double and vacancy. Thus every link has
unconditional weight 2/[n(n−1)] and success has probability
2/n. This proof assumes a tree and the fair v5 placements.

The collar values at a strict visit produce the same
relative minus between the two positions of the lower.
The exterior and the final position determine every field
on the tree. In the corresponding **joint** basis the
conditional preparation on link ij is (|i⟩−|j⟩)/√2 up
to a common phase. All subsequent contacts record equal
loads. Sum the outer products over the possible links.
With m = n−1,

    ρ_ok = L/(2m),        ρ_all = L/[n(n−1)].

Here L is the unweighted tree Laplacian. The second
formula counts per launch, giving zero release weight
to failures. The constant vector has zero weight. A
sharp copy of the position at birth keeps the diagonal
and removes every off-diagonal entry. In particular
this pair sign is a comparison of the lower and the
neutral partner. It gives no exchange law for two
identical particles.

For any later unmonitored unitary release the largest
eigenvalue of ρ_ok is at most 3/m, since the degree
is at most three and |x−y|² ≤ 2(|x|²+|y|²). A rank r
comparison has probability at most 3r/m. Dilution of
an unlabelled mixture can therefore hide a particular
mode even when an individually addressed excitation
survives. This estimate concerns the mixture. It is
independent of how fast a single excitation decays.

## How to measure the source without knowing the sign

Use the [terminal rows](../INVERSE.md#why-two-orders-suffice-here)
at the first 96 encounters of each leaf in **one** order.
Every successful preparation in this experiment is a
mixture supported on the two ends of individual links.
Admit arbitrary mixing weights, arbitrary complex coherence
on each link and arbitrary diagonals. There are n+2m real
coordinates in the Hermitian span. Neither a constant
total weight nor a prescribed sign enters the inversion.

[The ball certificate](../tomography.py) checks the
restricted matrix A for each order separately. The
smallest eigenvalue of AᵀA exceeds .25. The inverse
error multiplier is at most two. This explains why
there is no conflict with the [one-order ambiguity](../INVERSE.md#why-one-order-is-insufficient)
for unrestricted mixtures.

| Level | Owners | Possible inputs of all ordered inputs, original / reversed | Success | Minimum eigenvalue, original / reversed |
| --- | ---: | --- | ---: | --- |
| 1 | 21 | 220 / 252 of 420 | 2/21 | .39973 / .42554 |
| 2 | 19 | 142 / 118 of 342 | 2/19 | .26897 / .27035 |
| 3 | 21 | 196 / 194 of 420 | 2/21 | .42625 / .40662 |
| 4 | 17 | 132 / 136 of 272 | 2/17 | .33447 / .32150 |

Each input frequency is the joint probability of success
and terminal arrival. Count failures as zero. Check the
trace separately against the success rate. For R = 2^36
trials and risk η = 10⁻⁹ put h = log(4/η)/R. A rate p̂
gives p ≤ p̂+√(h/2)+δ by Hoeffding, with δ = 2·10⁻¹¹
for numerical propagation. Use this upper limit u in
the two-sided Bernstein radius √(2uh)+2h/3+δ. The two
bounds together spend at most η. Sum the squared radii,
take the square root, add the enclosed least-squares
residual and the row rounding term as in the
[two-order calculation](../INVERSE.md#what-did-the-receivers-predict),
then multiply by two. The largest certified Frobenius
radius for the simulated records is .000114. The largest
realized error is .00000212.

## What work do the homes compare?

Electric work is Σ E²/18. Keep the work unit of the
[v5 instrument](../../../SPEC.md#electric-work). Let B be
the initial mean d(reference,a)/2. The mean immediately
after the strict visit on **successful** copies is
n B/(n−1)−1/4. Indeed the endpoints of each link
have depths differing by one, and summing their depths
over links gives twice the total depth less m. To find
the primary change subtract the initial electric work
of those very inputs with their success weights. The
[full tape calculation](source.py) keeps both contributions
below, each per original attempt.

| Level | Initial B | Success change, original / reversed | Failure change, original / reversed |
| --- | ---: | ---: | ---: |
| 1 | 2.333333 | −.001860 / −.010045 | −.008185 / .008185 |
| 2 | 2.289474 | −.005117 / −.000731 | .004386 / −.004386 |
| 3 | 2.357143 | −.008222 / −.003609 | .004613 / −.004613 |
| 4 | 2.147059 | −.009134 / −.001091 | .008042 / −.008042 |

During release use disjoint active links M, g = π/4,
and their full swaps Sₑ including the fields. The
exchange work is 6g Σ⟨I−Sₑ⟩. On the one-lower sector
the link minus projectors in a matching are orthogonal,
so one binary bank with probability p₋ reads 12g p₋.
Activation at birth costs, per original attempt,

    6g Σ_{ij in M} (deg i + deg j + 2)/[n(n−1)].

Marking the lower removes the +2. The extra activation
cost follows from coherence despite identical initial
electric readings. Endpoints also record their sharp
lower probabilities. On each active link oriented i to j
the signed change is 3 times the change of j's occupation,
and the opposite change at i. A nonzero field has magnitude
three and its sign follows from the reference side.

The work of changing matchings equals the incoming
exchange work less the recovered outgoing work at the
same stop. Include zero exchange at both outside ends.
Each fixed generator conserves its own sum of electric
and exchange work. The complete switch sum therefore
equals the electric change. This identity charges the
controller for travel. The following original and
reversed experiments use the first 17 matched layers.
Each position is read at the home's last incident
contact through the corresponding layer. Between its
own contacts its probability is unchanged. The exchange
banks read the two ends of each active contact on
independent copies. These are appointment counts, with
no identification of the layer index as elapsed time.

| Level | Activation | Shutdown | Net release | Net with mark |
| --- | ---: | ---: | ---: | ---: |
| 1 | .26928 / .26928 | −.16722 / −.10682 | .01932 / .02550 | .01500 / .01467 |
| 2 | .49604 / .50982 | −.43200 / −.47855 | .02804 / .03333 | .01305 / .01535 |
| 3 | .34782 / .35904 | −.09211 / −.11019 | .02661 / .02133 | .01600 / .01286 |
| 4 | .64102 / .43312 | −.05756 / −.13740 | .03791 / .02709 | .01968 / .01466 |

The table gives simulated means per attempted preparation.
The primary field changes are separate. No controller
efficiency or cost of the comparison tape is assumed.
The [held checks](work.py) multiply the reconstruction
radius by the square root of the tested projector rank
and add a frequency radius. Signed transfers use both
stops. Across all settings the largest discrepancies
are .00000132 in lower probability, .00001433 in signed
transfer and .00002991 in individual switch work. The
largest field versus switch balance residual is .00007117.
There are 23,408 frequencies, including the marked controls.
The joint sampling risk is at most .000023408.

The calibration specifies g and the work per phase. It
does not determine the absolute price of the initial
double or a rest price per lower. A phase common to all
successful words leaves every terminal probability
unchanged. See the [motion test](MOTION.md) for what
changing the exterior can do to the reading.

## Replay

Under `model.candidate_laws.reciprocal_seam_v5.research.surface.formation`
run `source`, `work`, `trails`, `terminal`, `shorten` and
`guide` with `python -m`. Use the model test dependencies
and `python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5`.
The operator arguments are informal. Lean verifies the
integer path bound and scalar work identities.
