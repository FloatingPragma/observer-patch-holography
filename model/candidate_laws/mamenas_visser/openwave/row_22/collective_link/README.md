# Does the sweep-48 endpoint pair its arrival with a native link?

After four sharp moves from the level-202 face to the slice center, the center receiver still agrees with the original partner above the separable-pair bound. The observer reading the last vacated stock stays below that bound. An independently supplied link with an active exchange reverses the result. This local replay tests the pairing premise of the [finite Gauss construction](../../../../../../paper/tex_fragments/NATIVE_QUANTUM_GAUSS.tex). It uses a known formed-pair witness, archive-derived preparations and simulated detector counts. [Design](DESIGN.md) · [Complete observer records](records.json.gz)

## What the observers compare

The source is the returned ((+,-,-)) word at ports (1,5,9) of owner ending in 23753, at sweep 48. Move the marked return from port 1 through ports 0, 10 and 2 to the reciprocal gateway at center port 1, owner ending in 23758. The holder at port 5 and the archived reference at port 9 retain their positions. The replay checks all 96,000 registered polarization bits from the four-owner accession and confirms the same 1,000 gateway banks at both ends. Port 0 receives a supplied clear vacancy because its recorded stock is marked. At ports 10 and 2 and at the center the clear stocks are prepared from their archived analyzer frames. [Original face witness](../collective_endpoint/README.md) · [Archive accession](../archive_colour_families/README.md)

Every booking records its sign and whether the material stayed or arrived. A first stay stops the attempt. For each admitted sign word and each of four bases the receiver, original partner and link observer record a joint triple of qutrit labels. The receiver and vacated-stock analyzers carry the recorded local turns. The stationary observers use the conjugate basis. For either partner the sum of the four same-label probabilities is (1+3F). A lower bound above (1/3) certifies entanglement for that pair. [Finite four-basis detector](../../stock_transport/Transport.lean)

| Preparation | Fidelity with original partner | Fidelity with separately read link |
| --- | ---: | ---: |
| Coherent face, archived clear link stock | 0.337091 [0.33571, 0.33854] | 0.304708 [0.30332, 0.30627] |
| Same face, intermediate addresses copied | 0.139054 [0.13811, 0.13999] | 0.324225 [0.32331, 0.32512] |
| Coherent face, tracial final vacancy | 0.337091 [0.33565, 0.33847] | 1/9 [0.10972, 0.11263] |
| Supplied Bell link, exchange idle | 0.337091 [0.33564, 0.33857] | 1/9 [0.10975, 0.11262] |
| Supplied Bell link, exchange active | 1/9 [0.10967, 0.11248] | 1 [0.99880, 1] |

The bounds enclose both seeds, both controller arms and all 16 sign words. They are simultaneous 99% counting bounds for draws from the computed laws. The same-start record keeps the initial out-and-back reference refusals, face losses, and all route stays. The four sharp moves succeed with probability (1/16) conditional on a returned face, and each complete signed word occurs with probability (1/256) on that denominator. Counting from the original coherent-face preparation, about 7.42 in 100,000 starts reach the center on any particular sign word. There are at least 10 million joint tag triples per basis and complete sign word in the coherent-face arms. [Detector replay](measure.py) · [Independent count reduction](test_records.py)

## Finite implication for this instrument

For an opposite-sector pair, a sharp move selects only the (sS/2) term from the sign-(s) booking ((I+sS)/2), followed by one unitary on each output register. This identity holds for every input qutrit label and any spectator reference. The replay verifies all basis entries of both signs at each actual booking. Removing just those local frame changes leaves the travelling register and its original references in their incoming arrangement of correlations. The prepared vacancies form a separate product factor on every accepted word. Tracing out any remaining reference or using any decoder on those vacancies still gives a product of the receiver and decoded-link marginals. Its Bell overlap is bounded by (1/3) by Cauchy–Schwarz and convexity. Even a pure vacancy can give positive same-label agreement. A tracial vacancy gives exactly (1/9). [Sharp-transfer proof](../../stock_transport/Transport.lean) · [Machine-checked product marginal and tracial reading](Vacancy.lean)

The supplied control has an independent Bell pair at the gateway, with one end at departure and a separately addressed far end. Exchanging the travelling qutrit with the near half moves its old partner correlation to that supplied near register. The receiver then reads the far partner with unit fidelity. This verifies sensitivity to the switch of pairing. The native comparison therefore rules out that switch on this particular staged sharp route, including for decoders confined to the vacated stocks.

## Work read from those same sign records

Each minus writes one rung from the supplied switch into the sign pointer. The recover arm returns that rung to the switch. The dump arm posts it to a reset receiver. Orders, stopped prefixes, final triples and before/write/reset rung counts share the same record. The two reset modes give identical detector laws. Independent clock calibrations give an envelope of ([0.28507,0.28616]) radians per comparison period per rung across all three meters, containing (pi/11). Four minuses give zero net switch expenditure after recovery and four calibrated rungs deposited after dumping. The reset meter bounds that deposit between 1.14051 and 1.14430 radians per comparison period. The two work records are for the sign controller. The occupied-gateway follow-up tests a native pairing change with a separate cold receiver on the same starts. [Occupied gateway and cold receiver](../interacting_link/README.md) [Switch calibration and controller proof](../../row_02/released_energy_receiver/CONTROL_RESET.md)

## Replay

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_22.collective_link.measure
.venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_22/collective_link
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_22/collective_link/Vacancy.lean)
```
