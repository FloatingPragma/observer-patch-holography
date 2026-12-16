# Can either observer turn the two reports into a regional entropy?

**The frequencies distinguish a change of profile. Every positive entropy slope passing the controls loses that distinction.** This result includes arbitrary conditioning on another deterministic reading of the same eight outcomes.

[Enumeration](eight_regions.py) · [Counts and exact derivatives](eight_regions.json) · [Independent enumeration](test_eight_regions.py) · [Source recovery](bin_profile.md)

## 2a · Which observer comparisons count?

Use [the independently written exterior letter](blind_bins.md) and the class at entry 1235, with the same five signs, one continuing write, terminal letters and uniform blank. These are simulated follow-ups. After comparing records the holders have eight possible pairs in order 00,01,02,03,10,11,20,30, each of probability 1/8 at the blank. Keep all trials. No new measurements are required.

Allow ordinary Shannon entropy of any deterministic report X, or H(X | Y) with any other deterministic report Y. The partition P for (X,Y) refines the partition D for Y. Conversely every nested pair is realizable. This removes aliases from renaming answers.

For any one partition the slope equals minus the sum of the changes in block mass times log block size. Subtract the two slopes for a conditional entropy. Block sizes involve only the primes 2,3,5,7. The changes are rational on F, R and the two [profile-preserving variations](regional_null.md). Consequently a zero slope means that each of the four prime coefficients is zero, by clearing denominators and unique factorization. The checker compares integer coefficients. The independent replay includes the B turn and instead groups the blocks of each finer partition.

| Requirement | Nested pairs |
|---|---:|
| All, including equal partitions | 167,894 |
| Both controls vanish | 5,852 |
| Some response remains | 206 |
| Positive on F and consistent with nonnegative spatial weights | 16 |

Of the 206, exactly 188 have 87 times the F slope equal to −322 times the R slope. Two give the negative of the total-exchange slope. The other 16 have F = R = (9/16) ln 2 in the units of [the profile table](bin_profile.md). Among the 4,140 ordinary partitions only the original class C gives a positive slope passing the controls.

**There are only two functions behind the 16 successes.** One is H(C). In all 15 others the four C=0 labels have any common partition in P and D. The last four labels are split into classes 1,2,3 in P and merged in D. Thus their conditional entropy is H(C) − h(Pr(C=0)), with h binary entropy. The derivative of h at 1/2 vanishes. At finite changes the two functions can differ.

## 2b · Which spatial hypothesis does this test?

The [equal-step enclosing aperture](profile_area.md) about holder 3 predicts R/F = (4t−5)/(4t−2) < 1 at finite t > 7, where t is squared radius in step units. At t=8 this is .9. Every passing report gives 1. At the 1/2048 contrast the corresponding difference of **linear predictions** is 1.90×10⁻⁵ nats. To separate them at a fixed normalization allow less than half that difference in combined errors on each prediction, including departures from linear response. At other radii this resolution changes.

Hence the [first-law split](shared_ceiling.md) is available on a record of total exchange. This alphabet alone supplies no positive first-order entropy with the required location dependence. The calculation leaves other probes, finer records, physically specified edge terms and other spatial calibrations open.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.eight_regions` from RER.
