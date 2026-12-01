# Local response laws for the two coupled spin readers

## Test specification

Use the coupled v2 release at `dfd616d9440efad2fc979b05ed17c442ece11272`. Test every signed chart, every current trial, both outward and corrected return cohorts, and all nine choices of the active and held Cartesian axes. The compiler supplies the singlet, the weak rotation and the Born probabilities. The question is whether setting-independent local spin instructions can give the same *joint detector readings*. Published idle-axis counts and the source formula are known. A fresh comparison of deposited data is a retrospective source audit. No laboratory quantity sets a coefficient or cut.

1. For each of the 120 × 157 × 2 correlation matrices independently, test all 72 signed two-by-two Bell inequalities. Choose the first maximizing witness in lexicographic rectangle/sign order, with a tie tolerance of 10⁻¹², using only the compiled matrix. A local law may know the chart, service, cohort, history and shared random preparation. Each endpoint can use its own axis. Forbid a message or access to the other axis in this rival. Test the classification against deterministic instruction vertices, the signed-permutation rotations and independent finite convex optimization. Find the isotropic visibility at which the whole nine-setting table admits local instructions. Keep aligned and unviolated cases.
2. Read all reporting source rows of the published level-202 slice and the complete first reporting shard of the level-13 sphere, separately. Select acquired original weak pairs from their preparation and reservation. Keep counts of all other dispositions. Use the source's held axis and two terminal bits, preserving the original partner. Cross-check independent destination receipts where coverage permits. If an aggregate omits chart, trial, axes or paired returns, use the original rows. Record the input digests. Both a sibling that is the held partner and a third receiving owner are eligible. No selection uses a spin outcome. For each arm keep all nine setting counts, the four bit outcomes, the off-rectangle count, and wins/losses on each preassigned rectangle. The two arms share an enrollment; keep them separate.
3. Use a one-sided local-null test on each of the four region/arm panels. Conditional on fresh independent uniform settings, the win probability on each rectangle is at most 3/4. Use a predictable likelihood-ratio bet with alternative (4+S)/8 from that stratum and factor one off the rectangle. Allow for finite RNG bounded-choice bias when needed. A factor of 400 rejects at familywise 1% by the union bound. Separately compare the wins with their Born means at the actual settings, reporting a simultaneous two-sided Hoeffding bound across the four panels. A mismatch rejects that source/reader identification under the stated draw model. The keyed program is deterministic at a fixed seed; distinguish a model of fresh draws and a causal laboratory inference from an exact replay of its bytes.
4. On the deposited 320-owner pilot, seed 2026120113, rerun the released C++ sampler with identical geometry, primary inputs, reservation, detector choices and random streams. Change only the spin law to independent fair signs and to a transported singlet dephased in the held Z basis. Keep both arms, failures and original copies. Check the original pilot digest and all unaffected records. Distinguish finite pilot counts from the exact complete detector menu.
5. Test a rival with shared independent isotropic vectors and one classical bit from active to held reader. Select the vector with larger absolute projection on the effective active axis, send its index and use local signs. Derive its joint probabilities for every chart and setting, and verify a finite instruction implementation on the finite menu. Record the communication, randomness and frame information it assumes. Under independent settings, a violation of the zero-message bound and survival of the one-bit rival have different implications for interpreting the simulator.

## What the two observers read

A strict repair prepares the original weak pair. Its two owners retain the partner identity. A successful sibling booking authorizes the terminal read before the axes are drawn. One stock may reach its original partner or a third owner. The active source draws both axes and both outcomes. It sends copies to the original held owner and the receiving owner. Each arm uses a fresh matched detector draw on the same enrollment. The 157 trials are idle, one signed port pulse, or an ordered pair of distinct positive pulses. Outward transport applies current after chart transport. The corrected arm applies inverse chart transport afterwards. The two-qubit singlet, the weak representation of each pulse and the trace rule are supplied. [Native sampler](../coupled_run.cpp) · [Table compiler](../make_tables.py)

For active axis i and held axis j let Cᵢⱼ be the mean product of their ±1 readings. Both margins are fair. The four joint probabilities are (1 + ab Cᵢⱼ)/4 for signs a and b. In the ideal compiler C is the negative of the 3-dimensional rotation induced by the transported weak unitary. A common phase drops out. A change to this detector's physical interpretation requires independent observations of the relevant spatial rotation.

## Exactly which spin laws survive

**Zero communicated bits.** Suppose each observer receives only its own axis, with shared randomness independent of the choices. Absorb local coins into a common instruction drawn before either choice. The three possible responses at each end form sign vectors x and y. Hence C = E[xyᵀ]. For an orthogonal C,

    3 = tr(CᵀC) = E[xᵀCy] ≤ 3.

Equality forces x = Cy at every occupied instruction. Consequently E[yyᵀ] = I. Group the eight possible y by antipodal pairs. Normalization and the three zero off-diagonal moments give four independent equations: the four cube diagonals each have probability 1/4. Orthogonality and x = Cy therefore send the entire cube vertex set to itself. Cube edges have minimal nonzero length and are parallel to its coordinate axes. Their images force C to be a signed permutation. Conversely a signed permutation works by drawing y uniformly and setting x = Cy.

The local product tables are the sign-coordinate version of the cut polytope of the bipartite graph K₃,₃. This graph has nine edges and cannot contain a K₅ minor. Its only chordless cycles are rectangles. Thus the edge bounds and the oriented rectangle inequalities describe the full polytope. A common fair flip gives both margins without altering any product. If S is the largest rectangle sum, mixing the table with independent fair signs at source visibility v makes the entire table local precisely when v ≤ min(1, 2/S), with visibility one allowed when S = 0. [Barahona and Mahjoub, cut polytopes](https://www.lamsade.dauphine.fr/~mahjoub/Papers/BM86.pdf) · [Exhaustive tests and independent linear programs](test_polytope.py)

| Released arm | Signed permutations | Tables violating a rectangle |
| --- | ---: | ---: |
| Outward | 312 | 18,528 |
| Corrected return | 1,560 | 17,280 |

Across 37,680 tables the maximum entry error in CCᵀ − I is 5.9 × 10⁻¹⁵. The smallest violating score is 2.371783 and the largest is 2.805583 (local bound 2). A single visibility at or below 0.71286442 makes the whole menu local, to the precision shown. Aligned returned trials are exactly idle or two opposite port pulses. The weak projectors on opposite ports sum to the identity, so the two equal exposures impart only a common phase. The outward arm also requires one of 24 aligned charts.

**One communicated bit.** Write C = −R. For active axis i use a = Rᵀeᵢ and for held axis j use b = eⱼ. Share two independent uniform sphere vectors. The active observer selects the vector u with the larger absolute projection on a, outputs −sign(a·u) and sends its index. The held observer outputs sign(b·u). For sphere probability measure μ, the selected vector has density 2|a·u| because each original absolute projection is uniform on [0,1]. Its mean product is −2∫(a·u)sign(b·u)dμ = −a·b since ∫u sign(b·u)dμ = b/2. Antipodal symmetry gives both fair margins. This is the choice protocol of [Degorre, Laplante and Roland](https://arxiv.org/abs/quant-ph/0507120).

There is a finite implementation on the released menu. A deterministic message can select two held three-sign words. Its product table has at most two distinct rows after orienting their first entry positive. All 320 such vertices are enumerated. The compiler solves the nine product means and normalization, then assigns integer counts summing to 2⁵². A uniform ticket and one independent fair shared sign suffice. It compiled 7,980 banks of at most ten occupied instructions and compared their full joint laws with every original unrounded matrix. The largest total-variation discrepancy per setting was 2.03 × 10⁻¹⁵ on the reference run. The analytic result is exact for every ideal rotation. For each violating menu, one bit is the minimum worst-case one-way communication per arm given shared randomness and chart, trial and arm known in advance. Two independent executions suffice for two independent arm draws. [Executable protocols](one_bit.py) · [Instruction and ticket tests](test_one_bit.py)

## What the deposited readings reject

The full level-202 slice supplied 122,262 acquired original pairs among 10,003,960 reporting owners. The first complete level-13 shard supplied 12,831 among 1,048,576. Both measured samples used chart 30 exclusively. The other charts enter the compiler result only. All enrolled pairs count, including 53 and 28 respectively whose original partner address lies outside the reporting region. The whole source retains their two-bit reports. In the slice 54,852 bookings went to a third owner, and in the sphere shard 5,738 did. On corrected idle equal-axis readings, reassigning held partners within chart and axis changed 0/252 equal outcomes to 126/252 in the slice and 0/47 to 26/47 in the sphere shard. [Reporting and mirror counts](counts.json)

Reconstructing the chart from both pointed endpoint frames gives the recorded signed chart on 135,041 pairs. For the other 52 the receiver is outside the slice, and the transported mouth agrees. Replaying the terminal streams reproduces all 270,186 paired outcomes. Flipping a held result at both the source and its remote copy preserves their agreement but fails this independent check. [Reader and draw reconstruction](archive.py) · [Contradictory-record tests](test_archive.py)

| Region and arm | Wins / scored | Off rectangle | log₁₀ e | Native expected wins | Simultaneous half-width |
| --- | ---: | ---: | ---: | ---: | ---: |
| Slice, outward | 44,731 / 54,041 | 68,221 | 424.678 | 44,608.4 | 425.0 |
| Slice, corrected | 44,862 / 54,305 | 67,957 | 440.454 | 44,710.7 | 426.0 |
| Sphere shard, outward | 4,731 / 5,700 | 7,131 | 44.959 | 4,702.2 | 138.0 |
| Sphere shard, corrected | 4,796 / 5,832 | 6,999 | 44.931 | 4,778.9 | 139.6 |

Conditioned on the pre-choice history, each local instruction can win at most three of four uniformly drawn rectangle settings. With stratum bet p = max(3/4, 1/2 + S/8), the factor is p/(3/4) on a win, (1−p)/(1/4) on a loss, and one outside. Its conditional expectation is at most one. All four products exceed 400, giving a 1% familywise test by the union bound. The first rejection sampler gives exactly uniform settings under independent uniform words. For the source forecast the scorer uses the observed settings and the native 53-bit threshold; each residual is within √(n log(800)/2). This second bound assumes independent outcome words given the settings and enrollments. Both arms share the same settings. No product of their results is used.

The native positive control reproduces the deposited 320-owner pilot. Of 20 strict formations, six reached readout, thirteen lost their reservation, and one endpoint declined. On identical inputs and draws, independent fair spins change four of twelve reported partner outcomes. Dephasing the held spin in Z changes two and preserves every held-Z reading. The six pairs include three third-owner transfers. The active signs, clocks, reservations and unrelated bytes agree across all three laws. A fresh numerical table build differed from the deposit by at most 1.0 × 10⁻¹⁵ in any spin entry and produced the identical original and control observer buffers. The verifier also exercises ambiguous frame rejection with optimized Python. [Native replay](native.py) · [Controls](test_native.py)

## A zero-message rival for the fixed schedule

A separate deterministic control tests a different assumption. Give both readers the published seed, source address, booked chart, trial and arm in advance. The active reader returns its keyed fair bit. The held reader uses its own axis, predicts the scheduled active axis from stream 52, and computes the partner bit from the published parity word. It receives no message or actual active choice. Both bits agree on all 270,186 deposited paired outcomes. Thus even a very large score from this archive is compatible with a setting-predicting classical device. This construction uses the public scheduling key as shared information.

Change only the active axis after scheduling, cyclically by one or two of the three positions. Keep the held input, uniforms and original pair fixed. The native law now uses the changed axis; the predictor still uses the scheduled one. The following entries count disagreements in the held bit. These calculations interrogate the released response on the same recorded inputs; the archive contains one actual choice per event.

| Region and arm | Enrolled | Active +1 | Active +2 | Both held signs occur across three choices |
| --- | ---: | ---: | ---: | ---: |
| Slice, outward | 122,262 | 43,271 | 43,310 | 64,977 |
| Slice, corrected | 122,262 | 43,399 | 43,337 | 65,046 |
| Sphere shard, outward | 12,831 | 4,517 | 4,562 | 6,839 |
| Sphere shard, corrected | 12,831 | 4,612 | 4,638 | 6,985 |

This gives a sharp bound for the three same-randomness histories together. A reader with the same held input and same shared random state must return one bit for all three active choices. When both signs occur it must miss at least one history. Returning the majority bit for that booking and arm attains one miss; on constant triples it attains zero. Summing the last column, every such fixed assignment misses at least 143,847 of 810,558 held-bit comparisons. This is a bound on reproducing the specified coupling of replay histories. The probability law alone does not specify how outcomes in different experiments share random words.

The 320-owner pilot executes these interventions in C++. A temporary variant shifts the active choice immediately before logging and applying it. All 20 formations, all six acquisitions and all fourteen failed bookings recur. At +1 and +2 the scheduled predictor misses three and four of six outward partner bits and one of six corrected bits at either offset. Its own guess is only one possible fixed answer. Even the best fixed held answer per pair misses at least five of the eighteen outward comparisons and two of the eighteen corrected comparisons. Byte comparison covers the original, receiving and held owners. [Native intervention](native.py)

Every native held marginal is fair under fresh independent draws because its keyed parity decision is combined with an independent fair active sign. A difference at fixed random words therefore supplies no signal that one observer can read locally. A discriminating physical experiment needs independently generated late choices, retained choice and detection times on both arms, and a demonstrated interval that prevents a message from reaching the other reader before it commits its result. The present observations impose no such timing cut and identify no particle species.

## Reproduce

From the repository root, the default command reads the two authenticated compressed count tensors and the measured chart, using 29 KB of binary fixtures. It prints every setting and bit total along with the four panel tests. The full source option checks the measured chart against the original v2 table and classifies all 120 charts. The archive option rereads every reporting shard and verifies the lossless counts. The native control run needs a POSIX C++17 compiler and the model test requirements. [Published v2 source bundle](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/source.tar.gz)

```sh
p=model.candidate_laws.reciprocal_seam.coupled.spin_test
python -OB -m "$p"
python -m pytest -q -W error model/candidate_laws/reciprocal_seam/coupled/spin_test
python -OB -m "$p" --source source.tar.gz --lotteries
python -OB -m "$p.archive" archive-dir --fetch
python -OB -m "$p" --source source.tar.gz --archive archive-dir
python -OB -m "$p.native" --deposited-source source.tar.gz
python -OB -m "$p.native" --deposited-source source.tar.gz --intervene-active
```
