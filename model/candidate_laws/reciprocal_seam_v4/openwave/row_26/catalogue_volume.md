# Can the catalogue supply a volume comparison against a blank?

**The issuer can detect the added neutral occupant in every eligible three-holder release. Its charge and electric readings can miss the change completely.** This tests which local records could support a [weighing experiment](weigh.md). No proper volume or mass has been measured.

[Calculation](catalogue_volume.py) · [Twelve settings](catalogue_volume.json) · [Checks](test_catalogue_volume.py)

## A comparison on 164,592 issuers

Use [these eligible entries](../rest_reference/eligible.md) in the Level 202 catalogue, radius 13,952, seed 2026120202, release 20261203-electric-seams-v1. The manifest SHA-256 is `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The calculation checks the manifest, panel assignments and supporting receipt digests. Each issuer A has partner H and a distinct vacant neighbour B. Each admits two supplied starting field settings, 0 and −1 on A–B. Count each issuer once. The example addresses in the receipt name one triple per panel pair.

On fresh simulated copies use the [sharp release](../rest_reference/neutral_order.md) in recorded priority order. Keep the lower, both initial electric readings, fixed exterior electric balance, isolated links and continuing count of A the same. In the blank replace the upper U by a vacancy V. Both have zero charge. This removes one neutral occupant only. An actual matched experiment would also have to account for the apparatus, where the removed upper went, and any change of stress outside the compared region. The archive supplies no blank or later history.

After two counts compare the lower, upper and vacancy frequencies at A using charge and occupancy. At 1358958105 with H = 1358958110, B = 1358958107 and gate setting 0, the probabilities are

| Preparation | Lower | Upper | Vacant |
|---|---:|---:|---:|
| Loaded | .250302 | .499849 | .249849 |
| Blank | .250302 | 0 | .749698 |

Through this stop the terminal lower distribution over all three sites agrees between arms. The first two visits use different links. Each terminal lower position has at most one path of lower positions, and exchange on the remaining neutral pair preserves norm. On the tree the electric readings follow from the position and fixed exterior. Thus the full simultaneous sharp charge and electric distributions agree. This statement concerns terminal measurements on undisturbed copies. [Exchange sign measurements](../rest_reference/neutral_order.md#an-earlier-comparison-using-a-link) can respond earlier.

If u and v are the loaded upper and vacancy probabilities, the increase in entropy of A's three answers equals (u+v) times the binary entropy of u/(u+v). It ranges from .3467828 to .4775447 nats across the twelve settings. With each probability accurate to .0001, each normalized table has total variation error at most z = .00015. The two entropy errors together cost at most twice the binary entropy of z plus 2z ln 2, leaving a gain above .3435 nats. This follows by coupling the two tables being compared for error, flagging a mismatch and allowing either of the other two answers upon mismatch.

At the [first charge separation](../rest_reference/neutral_order.md#one-local-question), count three or four, the loaded lower rate exceeds the blank's on 102,962 issuers and falls below on 61,630. The same sign holds at both field settings for each issuer, with absolute shifts above .01293. A single monotone function of that later rate cannot give a strict decrease of inferred area on every panel in response to the earlier gain. The comparison does not require the area interpretation to hold.

## A stationary control with no timing loophole

For a separate control draw the lower position uniformly, including its corresponding electric writes. On the two remaining sites compare VV with the coherent even order (UV+VU)/√2. For each of the three positions put the same even combination there. Every allowed exchange maps this combination to the corresponding combination at the new position, with the same electric write as on VV. Charge measurements preserve the correspondence. Thus the uniform mixture on the three even alternatives, like the blank mixture, is stationary under each visit. The [neutral symmetry](../local_energy/NEUTRAL.md) makes **all histories** built from these internal charge, electric and exchange instruments agree, including adaptive sequences. The active odd rate is 1/3 in either preparation. No extra known neutral port, occupancy reading or preparation label is allowed in this equality.

Now include occupancy on separate copies. The blank at A gives (1/3,0,2/3) and the even control gives (1/3,1/3,1/3). On the pair A,H retain coherence of the two neutral orders by resolving their exchange sign when the lower is at B. Otherwise read the lower position and whether the remaining site is occupied. The blank has three equally likely outcomes. The even control gives one outcome of probability 1/3 and four of probability 1/6. The entropy gains at A and at A,H therefore both equal **2 ln 2 / 3 = .462098 nats**. On the whole triple a register retaining even order instead gives zero gain. Reading each neutral position sharply would add ln 2 there. These distinctions matter when identifying the physical entropy.

Consider assigning A and A,H to nested proper balls of radii R and 2R on the loaded arm. Assume the two blank balls are flat, each proper volume matches its partner, and the chosen registers give the bulk entropies with the same saturated area balance and positive η. The [two-ball prediction](annular_mass.md) requires an annular volume excess in units of 4πR³/3 of

    (4+d)^(3/2) − (1+d)^(3/2) − 7 > 0,     d = (2 ln 2 / 3)/(η 4πR²).

The sign follows by differentiation from zero at d = 0. A geometric survey using only the indistinguishable internal histories above would instead report identical boundaries and volumes, hence zero excess relative to its flat blank. Already one unchanged boundary at fixed volume would require at least .462098 nats of combined slack in the [finite comparison](finite_surplus.md). This excludes that combination of interpretations. It leaves other observer records, regional assignments, entropy conventions and a genuine independent volume calibration open.

## What happens with the prescribed sharp placement?

At fixed starting lower the sharp placement is an equal amplitude sum of even and odd orders. The same instruments preserve the two sectors. Every outcome history on the sharp launch therefore has the same probability as on a fair mixture of the blank and the odd launch. The latter mixture has the upper present on only half the trials. This equality includes the internal duration generator. It applies to the comparison without the launch label. The catalogue itself specifies the sharp inventory.

As controls the odd stationary mixture gives active odd probability 2/3. For a direct count, let the three holders sum their reports of occupied neutral sites on each trial. At every stop this distinguishes a fixed upper, no upper and a half-loaded mixture in mean. Neither the count nor a fitted function of it supplies a proper volume. The comparison covers only the screened triples and the named instruments. It gives no mass bound for the lower, the whole formation or other catalogue entries.

Replay from the repository root with `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.catalogue_volume`. The three probabilities, entropy gains and later shifts in the receipt use units of 10⁻⁹.
