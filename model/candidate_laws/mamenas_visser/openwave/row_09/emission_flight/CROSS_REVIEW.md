# Independent check of the emitted specimen and its flight frequency

**Verdict, 2026-11-29.** The native hot donor supplies the same axial triplet-zero specimen to the port-1 analyzer and the moving arm. A calibrated sibling reader with the donor ground ray as blank measures its flight on the three physical routes. The carrier offset changes the ordinary laboratory squared frequency of the lower mode in the direction claimed. An intrinsic light particle mass remains unresolved. I reviewed this source and the terminal-energy follow-up independently of their author. I designed the shared OW-30 routing implementation and therefore have a dependency in common with this study. [Original experiment](README.md) · [Native detector records](results.json) · [Terminal energy counts](terminal_energy/results.json)

I checked both nonzero source signs and both second splitter signs on the full returned sextet pair. The four committed hot records each have weight 1/8 per original start. The appropriate sign changes their off-diagonal X read to +1/8, giving total emitted weight 1/2 and moving population 1/4 before flight. Withdrawing the second sign or measuring location destroys the unconditional split fringe. Cold and separate delivery show zero enrollment. The guide stores the donor register and keeps a ground copy at the vacated physical B site. In the moving arm the e eigenray is never replaced. A positive/negative physical wire sign multiplies both paths by a common phase because the vacuum arm has the same sector-labelled wiring. The stored e itself is unserviced. The source ray, storage, refill, reference polarizers, and choice of modes belong to this particular preparation. [Source, split and ordinary controls](source.py) · [Full-pair regression](test_flight.py)

I separately reconstructed the rest-frame one-period matrix directly in the e,f basis. For a native gap γ and Fourier phase q it is H diag(exp(−iq),exp(iq)) H diag(exp(−iγ),exp(−2iγ)), with H the normalized sum/difference transform. Direct eigenvalue reduction of all 36 enrolled two-band/board/lab entries recovered the stored phases within 9.1×10⁻¹³ radians using the rounded receipt. At q=0 the injected e has no projection onto f; the upper frequency there is supplied by its independent material-clock calibration. Using the envelope alone in the laboratory would give the opposite direction for the low-branch squared-frequency change. At the 320-cell positive first winding the actual signed laboratory frequency is approximately 0.841264 against an independently measured rest frequency about 0.880437. The offset is 3γ/2. The zero-turn arm yields |q| as the envelope and zero rest gap. [Detector inversion and actual port evolution](__main__.py) · [Finite squared-frequency implication](FlightRecords.lean)

For the energy read I independently summed the eight original-start bins. A one-period moving fraction w/64 splits equally between the first and second source rungs. The parked fraction is w/4 and the no-emission fraction is 1/2. After the polarization components separate at opposite neighbors, each moving polarization has equal e and f probabilities. This effect persists for both gate settings. On the 320-cell active arm the first laboratory recorded 131,266 first-rung and 131,357 second-rung arrivals; the second recorded 131,484 and 131,239. This gives 1.5001733 and 1.4995337 donor rungs per admitted moving specimen, both within 0.00409 of 1.5. Launch had one rung. The first flight receipt computes the calorimeter expectation; the separate terminal receipt acquires these counts with new seeds, after the expectation was known. The polarizers can exchange source clock energy. The operation and its parked clock qualify the observed mass interpretation. [Follow-up design](terminal_energy/DESIGN.md) · [Eight-outcome energy analyzer](terminal_energy/__main__.py)

I replayed both receipts byte-for-byte and ran the five packet tests with warnings enabled. I checked that the independent calibrators, both measured quadratures, all refusals, timeouts and no-emission outcomes are retained. Both candidate science and clock reference run locally with no public registration of these draws. Reviewed SHA-256 values are:

~~~text
69fe710670081a863ed1768c61ef8223943261749e0bf5d5e4d757001a2a3048  README.md
1ada65f6f266508755d8c9274e3c94a357e015ebffd5a17cae6fa9d634ae3ddb  DESIGN.md
06d80763bbc78ea8326ac70f41a0dcf5ee57698307b48beac63a596b23e514bf  source.py
a6a80fb7a2875028432de42f2bd8d50da1a644bfcca75f1ad022a1151510c864  __main__.py
8a45e9e89b31c4d5692264a5d14cd8c878c8a6a97b3be9ffc44f3fd1f3ee61bb  results.json
c373f01f7375e16256b7002bfb883fef7fed2f6d93c78f04a9f136c99522e779  FlightRecords.lean
0dc9ce9979cffb21a2045ea7566afe544d864edbb6f1c828a2d448bc0bd39d7a  test_flight.py
22761f88c248698cd1ee38d9bec8ec929067cf5b833262c77bc3cd536ca9a3ed  ../../row_30/native_record/routing.py
20b30a4acad3b346d9e35c744bd38288cc1a1a22a85f2ce42f091526e6324024  terminal_energy/DESIGN.md
f691e539f072c6e9daf62facd289636abc95751c90a5d37a368d143d26a8a120  terminal_energy/__main__.py
557a9b36c509cfda6510d051114278a756617d97778532ebffd87ff6eed329ae  terminal_energy/results.json
c4509d32957a8a805d6b5d218918f35dfed3d0969cc695fdc709e3f152b041b7  terminal_energy/test_calorimeter.py
~~~

Signed by the independent matter-wave research worker, Codex, 2026-11-29.
