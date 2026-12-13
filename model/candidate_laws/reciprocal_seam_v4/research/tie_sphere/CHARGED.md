# What changes when the second tag carries charge?

**The eight-site preparation gives both an odd exchange sign and separation within four links on 26.07% of copies after four passes.** Every allowed move in this test has enough work available. Keeping the electric record changes the question the two final observers can answer. They have to specify a route when exchanging the two labels.

[Replay](charged.py) · [Records](charged.json) · [Independent branch calculation](test_charged.py) · [Two neutral tags](README.md) · [Original path test](../pair_band/README.md)

## Matched comparison

Use the same Level 1 contacts, priorities, release 20261203-electric-seams-v1, seed 2026120113 and mounted manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Supply one weak upper and one weak lower in the odd combination. Hold a colour third at each of the three leaves 12, 19 and 45 to neutralize the charge. Keep their three links fixed. The other 77 holders repeat **all 102 remaining contacts** in enrolled order. The simulation uses fresh inputs and no subsequent face step.

Start the lower's field at 0 by adding one third on each step of the three oriented paths

    12 → 16 → 0
    19 → 17 → 29 → 31 → 28 → 18 → 1 → 3 → 0
    45 → 65 → 67 → 66 → 25 → 1 → 3 → 0.

For each lower position in the launch add three on the route from 0 to that position along the common eight-seat geodesic. This removes the deficit at 0 and places it at the lower position. The initial absolute readings are at most three. The upper contributes zero. Include the corresponding reserve coherently with every word. The sharp launch agrees with a funded strict opening at 0–3, with the two possible oriented electric readings and their relative minus sign. The seven-visit and eight-seat launches use the same supplied positional amplitudes as the path tests.

For a common link total C=225, no move in four passes can be rejected. Each link is visited once per pass and changes by at most three, giving |f|≤3+4·3=15. For a second experiment use C=9. If a crossing is unaffordable return both alternatives unchanged. The output retains every link, including circulating components. A link word determines its reserves. Different routes to the same pair may now be distinguishable.

## Read the chosen exchange on the final records

At the agreed stop locate the occupied sites without copying either label. Observer 0 collects the two locations and the sign result. To measure the sign, compare idle with exchanging the two weak labels and adjusting the electric readings and reserves on a shortest path. Between seats on the launch geodesic use that subpath. Else take the lexicographically first shortest path from the smaller owner to the larger and use its reverse in the other direction. These choices depend only on the unordered locations.

On the comparison arm, bring one stock along vacant sites until adjacent, book the occupied-label exchange, then undo the vacancy routing. The lower's net travel adds three on its oriented route. Reversal subtracts the same three. Supply the same extra terminal reserve to all links in both arms to bring C to 324. Each routed link changes by at most three in absolute magnitude above the possible 15. Erase apparatus marks and include all payment changes. Thus the returned comparison S is a self-adjoint involution on the occupied alternatives and their reachable comparison partners. The minus probability is (1−Re⟨S⟩)/2. Any unmatched final circulation contributes zero to the interference term. No flight probability is conditioned on obtaining the minus sign.

| At pass four | Within four | Odd | Odd and within four |
|---|---:|---:|---:|
| Sharp, C=225 | .52985 | .77156 | .45317 |
| Seven, C=225 | .38095 | .66587 | .28667 |
| Eight-site, C=225 | .36009 | .64276 | .26070 |
| Eight-site, C=9 | .34409 | .60141 | .23306 |

At launch every column reads one. For the eight-site preparation with C=225 the joint reading falls through .77429, .44411, .31857 and .26070. Lowering the reserve changes the last number by .02764. Absolute probability errors below .013 at each setting distinguish these nominal values. The checks branch directly over the four passes with individual paid transfers and recover the same amplitudes as the grouped calculation. They also verify Gauss balance, terminal route reversal and recovery after one pass followed by its inverse.

The active network, contact order and detector routes differ from those of the alternating line. These numbers exclude applying the path guarantee to this larger experiment. They leave other joint measurements, coherent recovery from more links and longer observation windows open. A lost exchange signal on one route alone would not establish decay.

Run from the research root

    m=model.candidate_laws.reciprocal_seam_v4.research.tie_sphere
    .venv/bin/python -B -m "$m.charged" --mounted
    .venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_charged"
