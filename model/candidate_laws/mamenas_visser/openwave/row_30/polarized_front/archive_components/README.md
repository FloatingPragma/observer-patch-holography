# How far can the registered polarization reach on the archived spheres?

**The source at owner 0 can reach exactly four owners on each of the archived level-6, level-12 and level-13 carriers. The largest sphere has 1,342,177,280 owners.** Starting at the actual collector, owner 0 port 1, the furthest accessible port is twelve active seam crossings away on each sphere. The separately identified changing owner 31,807 at level 13 has a different component. Its port 8 reaches 24 ports on two owners, to a maximum of four crossings. All four searches exhausted their frontier. [Boundary certificate](components.json) · [Original emitter and first-arrival theorem](../README.md) · [Original formation records](../../../../../../experiments/mamenas_visser_formation/README.md)

**Scope**: These components concern the nominated \(Q_p=0\) local turn on ordinary, separately delivered material. The finite propagation statement uses the earlier homogeneous Cartesian host and its source-independent booking calendar. The archive provided the actual carrier and historical public comparison records from its own formation preparation. No acquisition on the archive prepared the separate polarization-front experiment. A retained SWAP on the delivered material, a global announcement, or feedback routing using a distant sign can transmit a different observable. These findings locate a restriction on the OW-30 propagation premise. A dispersion relation needs temporal and spatial phase measurements on a surviving mode.

## Which gateways have zero material turn?

The checked-in archive manifest pins the size and SHA-256 of each gateway file. We streamed the original six, covering all 5,033,411,820 directed port-pair bytes. For each antipodal pair, the counts with the lower local port and the counts with the higher local port agreed globally within that level. Each physical gateway has two reciprocal entries. The original formation executable checked the swapped nibbles at both ends of every gateway. Our component search also checks each reciprocal slot directly from the source bytes. These are exact censuses. [Complete file hashes and counts](census.json) · [Original reciprocal-port check](../../../../../../experiments/mamenas_visser_formation/execute.cpp)

| Level | Owners | Undirected gateways | Exactly inert | Non-inert | Inert fraction |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 20 | 30 | 8 | 22 | 26.667% |
| 1 | 80 | 120 | 64 | 56 | 53.333% |
| 2 | 320 | 480 | 308 | 172 | 64.167% |
| 6 | 81,920 | 122,880 | 96,332 | 26,548 | 78.395% |
| 12 | 335,544,320 | 503,316,480 | 399,274,788 | 104,041,692 | 79.329% |
| 13 | 1,342,177,280 | 2,013,265,920 | 1,597,247,424 | 416,018,496 | 79.336% |

For opposite port vectors \(v_q=-v_p\), their algebraic conjugates are opposite as well. Both triplets have \(D_q=-D_p\). The native mean generator \((D_p+D_q)/2\) and commutator \([D_p,D_q]\) vanish, so \(W_{pq,s}=I\) for every allowed posted setting. The delivered channel repeats the same sector dephasing regardless of that setting. A definite-sector host returns with its original polarization. The other 132 ordered port-label pairs have a nonzero mean generator. A separate check used the actual Cartesian host and the maximal booked turn in both orientations. For the non-antipodal cases the summed orthogonal-polarization click probabilities \(D_{pq}+D_{qp}\) range from 0.3545579 to 1.1889346. All possible labels, including those inside the cells, are covered. [Generator and click calibration](components.py) · [Independent Rodrigues check](verify.py)

## Complete source components

| Level and starting port | All accessible owners | Active owner links | Inert boundary arms | Reachable physical ports |
| --- | --- | ---: | ---: | ---: |
| 6, owner 0 port 1 | 0, 4,096, 8,192, 12,288 | 3 | 6 | 48 |
| 12, owner 0 port 1 | 0, 16,777,216, 33,554,432, 50,331,648 | 3 | 6 | 48 |
| 13, owner 0 port 1 | 0, 67,108,864, 134,217,728, 201,326,592 | 3 | 6 | 48 |
| 13, owner 31,807 port 8 | 31,805, 31,807 | 1 | 4 | 24 |

The certificate contains all three original gateway bytes for each visited owner and each reciprocal witness, and the original three first-sweep observation bytes at every one of those addresses. Their offsets are three times the owner ID. The original recursive subdivision and root neighbour tables give the peer owner and slot. For example, all three origin components use the active route with port pairs \(10\to8,\;2\to0,\;8\to10\). Every remaining outgoing slot on that four-owner component has antipodal labels. Each owner supplies all thirty non-inert internal seams. Under the registered calendar every reachable port has a nonzero first-arrival term along a shortest active path. An unseeded component stays blank through every finite booking word by induction. The full-file counts say how many active gateways exist elsewhere. Their component-size distribution at the high levels was outside the enrollment. [All raw rows and shell multiplicities](components.json) · [Published recursive peer reader](../../../../../../experiments/mamenas_visser_formation/reader.py)

## Public AB signs at a sealed material boundary

On the primary level-13 archive, owner 0 slot 0 (port 3) meets owner 268,435,456 slot 2 (port 0). Its two gateway bytes are reciprocal. Both observers recorded \(+,-,-,+\) at their four offers. The first and fourth reading pairs at the owner-0 end were both \((1,1)\). Such readings can carry polarization established before the inert contact. At the separately enrolled active link, owner 31,807 port 8 and owner 31,805 port 10, both ends recorded four negative signs. Across all twenty-two enrolled inert boundary arms, the archive contains **24 negative AB signs among 88 offers**. They split 6/24, 9/24 and 8/24 at the origin on levels 6, 12 and 13, and 1/16 at the separate active owner's level-13 boundary. Comparing a public SWAP sign and changing the recipient material via its posted turn are independently readable events. [Gate and sign bytes](components.json) · [Formation control for owner 31,807](../../../../../../experiments/mamenas_visser_formation/boundary_control.json)

## Reproduce and verify

Run from the reverse-engineering-reality root. The first command needs only Python's standard library and the checked-in packet. It verifies the archived protocol, all selected reciprocal addresses and raw signs, the exact closed components, the full-file census arithmetic and the polarization criterion. Flat original SHA-256 digests bind whole files. The second command can independently authenticate the extracted rows against those published digests by reading them in the **same pass** as the full hash. The original volume is opened for reading only.

~~~sh
packet=model/candidate_laws/mamenas_visser/openwave/row_30/polarized_front/archive_components
archive='/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129'
python3 -B "$packet/verify.py"
python3 -B "$packet/verify.py" --archive "$archive"
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_30.polarized_front.archive_components.components "$archive"
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_30.polarized_front.archive_components.scan "$archive"
~~~

The mutation switch `--mutate` changes one stored port label at owner 31,807. The offline checker rejects its reciprocal. The designated sources and closure limits were registered locally after the earlier small-board and formation results were known. [Local design](DESIGN.md)
