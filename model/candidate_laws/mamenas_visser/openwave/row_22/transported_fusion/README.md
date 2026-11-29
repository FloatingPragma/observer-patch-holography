# A transported source signature on the same trials that write link work

Two simulated stations distinguished an enrolled parity endpoint from a tracial routing vacancy **after each had written the same odd link and actually crossed the gateway**. At the receiver, two local endpoint standards and two successive native SWAP signs gave signed products **0.15181 and 0.15207** for the transported endpoint, versus **0.12336 and 0.12368** for the vacancy when every posting, receiver setting and work outcome was matched. The simultaneous 99% counting half-width is below 0.00132. This extends the [centre-twist comparison](../endpoint_colour/README.md): the discrimination here comes from the transported material interacting with local standards. [Complete joint counts](counts.json) · [Independent decoder](decode.py)

## Same-source joint record

Start with the earlier fixed pins at cells 0 and 13, separated by five gateways on the enrolled path 0–1–2–9–18–13. On independent matched replicas use the original endpoint material or substitute the measured tracial routing vacancy at the visited end. The two extraction routes, 0→4 and 13→12, leave that path in opposite sorted-edge orientations through initially even links. Each station reconstructs its own endpoint stock, resident link, and charged and tracial pilot postings from its pinned input bank. The route compiler checks local staging and restoration. [Writer, preparation and readout](../flux_work/README.md)

1. The visitor meets the real resident link for the six posted native visits. Read the sharp exchange sign and the commuting even/odd code census, including out-of-code signs. A sharp odd stores one exchange unit by the calibrated receiver theorem. Both the original charge mixture and the tracial vacancy survive their respective local turns, so the material presented to the gateway is the actual returned visitor. A second vacancy arm uses exactly the pin's posting. This controls for the source-specific booking and gives the identical link output on the two stocks.
2. At the single external gateway, two independent tracial self tests commission a null turn on either delivered sign when both are negative. Both outgoing sectors resolve the original stock's destination. On each successful branch the destination receives the entire source registration with conditional transfer map equal to the identity in the registered basis. The total arrival probability is 1/18 on these original starts. Both SWAP signs, refused self offers, stays and all work outcomes remain in the file. The before-dwell and after-arrival trials use the local observers' appointment counts; the result requires no external clock conversion.
3. Name the actual arrival A. Load two copies of the same local comparison material at B and C. On separate original-start banks measure AB, AC, BC, or AB followed by BC. On the two-contact run the second comparison uses the actual conditional output of the first. The common previously commissioned null turn and the sharp SWAP readout are identical at each receiver. A measured SWAP sign on three stocks of one material type can depend on their preparation; the receiver needs no source label to set its operation. The tracial-standard control replaces both local comparison stocks on independent replicas.

The four work outcomes, three self-refusal categories, both transfer signs, stay/arrive outcomes and all applicable terminal signs form **one joint table per original-start setting**. Endpoint role, station, gateway, local standard and assay select that table. This joins the observed unit of recoverable work to the material signature. Its staged-launch denominator excludes the earlier commissioning samples and local routing retries; the underlying staging maps were independently verified. The conditional sign statistics use the recorded number of arrivals rather than the number offered.

## Both observers' readings

At 13→12 the following are means on actual arrivals with odd link work. The three-stock antisymmetry column is an inferred probability from four exchange readings. Each station's 99% simultaneous half-width is below 0.00132 for either sign mean and below 0.00110 for the probability.

| Arriving material; two local endpoint standards | Station | AB sign | AB then BC, product | Antisymmetric probability |
|---|---|---:|---:|---:|
| Enrolled endpoint | A | 0.37147 | 0.15181 | 0.03166 |
| Vacancy, ordinary posting | A | 0.33365 | 0.12362 | 0.03483 |
| Vacancy, same posting as endpoint | A | 0.33338 | 0.12336 | 0.03482 |
| Enrolled endpoint | B | 0.37108 | 0.15207 | 0.03173 |
| Vacancy, ordinary posting | B | 0.33330 | 0.12334 | 0.03491 |
| Vacancy, same posting as endpoint | B | 0.33365 | 0.12368 | 0.03484 |

Each setting has **268,435,456 starts**. In the endpoint's 13→12 sequential comparison, 14,922,185 and 14,910,495 arrivals were read; every one had written an odd link. Both pin–vacancy distinctions recurred at 0→4, on both the complete arrival bank and the odd-work subset. With two tracial receiving standards the contrasts were compatible for both materials. Ordinary vacancies wrote odd on about 99.818% of starts; vacancies on the matched posting wrote odd on all starts just like the pin. The joint work calibration is conditional on the finite commissioned link and sharp receiver construction.

## Finite inference and scope

For the recorded signs a sharp native exchange has mean tr(AR) against local standard R. Sequential signs on AB and BC give the expectation of (S_AB S_BC + S_BC S_AB)/2 by the two Lüders branches. On independent A,R,R this is Re tr(AR²). The projector on the fully antisymmetric three-triplet subspace is the signed average of all six permutations. Therefore its probability is

    (1 − ⟨S_AB⟩ − ⟨S_AC⟩ − ⟨S_BC⟩ + 2 ⟨sign_AB sign_BC⟩) / 6.

The enrolled source weights are approximately (0.49232, 0.25384, 0.25384), whereas the vacancy has three equal weights. With endpoint standards the predicted sequential signs are 0.15204 for an arriving pin and 0.12375 for a vacancy. With tracial standards both are 1/9. These formulas use only ordinary triplet permutation statistics. They explain the full distinction without assigning a fundamental centre charge, a conjugate endpoint, or an SU(3) gauge interaction. The two fixed ends have the same enrolled weights; both have the same predicted transported signature. The antisymmetric projection measures comparison symmetry among the three supplied triplets. A spontaneous bound particle or a new force would require other observations. **OW-22 remains Partial.**

Each absolute conditional sign estimate uses the registered original number entering that subset and a Hoeffding radius with 2,048 comparisons at 99% family coverage. The probability bounds sum the four component errors with their displayed coefficients. The simulated draws are conditional on the source construction, its observer settings, and ideal routing; counting intervals exclude systematic delivery errors on an uncommissioned physical apparatus. Raw multinomial probabilities are rounded to a 10⁻¹² grid, with effects well below the reported precision.

## Replay

From the RER root:

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_22.transported_fusion.measure
python3 -B model/candidate_laws/mamenas_visser/openwave/row_22/transported_fusion/decode.py
.venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_22/transported_fusion
~~~

The decoder imports no experiment library. For each link-code outcome in order (coded even, coded odd, outside-even, outside-odd), read the first three refusal bins. Then, for each original transfer sign (+, −), read the stay count followed by either two terminal sign counts or the four sequential sign counts (++,+−,−+,−−). The regression tests check the permutation identity on independent noncommuting prepared materials and require the decoder to reject a substituted vacancy bank.
