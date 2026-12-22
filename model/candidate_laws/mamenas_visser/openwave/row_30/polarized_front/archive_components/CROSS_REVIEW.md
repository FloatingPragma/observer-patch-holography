# Independent review of the two level-13 material components

From owner 0 port 1, a receiver can register a change of Cartesian polarization at exactly 48 ports on four owners. From owner 31,807 port 8 the corresponding set is 24 ports on two owners. These are reachability statements for the specified source and homogeneous host with ordinary product delivery. The archive also contains negative comparison signs shared across material boundaries. A public sign and a change in the remote polarimeter are separately testable records. [Front preparation and first-arrival instrument](../README.md) · [Component certificate](components.json)

## Original geometry and reciprocal checks

I opened both original USB directories read-only. In `strict-level13-seed20261126`, I verified the manifest against the formation copy and authenticated all five original compressed shards needed here (indices 0, 64, 128, 192 and 256, totaling 124,832,446 bytes). The source format stores 1,048,576 owners per shard and 4,096 per zlib frame. For each queried owner I inflated its frame, read the three little-endian neighbor identifiers at bytes 32–43 of its 48-byte record, and took the gateway triplet directly from bytes 44–46. I read the separate formation file at offset three times that owner and checked the triplets for equality. For each neighbor I found the slot pointing back by searching its own three archived identifiers and checked the reversed gateway nibbles. This used the stored neighbor identifiers throughout, independently of the recursive address reader and the component search under review. [Original geometry format](../../../../../../experiments/mamenas_visser_formation/geometry.py)

The table gives every slot in archived order. A dagger marks a gateway whose posted turn can change a Cartesian receiver. All other slots have identically vanishing rotation generators. In a gateway byte the low nibble is the local port and the high nibble is the remote port.

| Owner | Three gateway bytes (hex) | Slot 0 peer/return slot | Slot 1 peer/return slot | Slot 2 peer/return slot |
|---:|---|---|---|---|
| 0 | `03 21 8a` | 268435456/2 | 3/2 | 67108864/0† |
| 67108864 | `a8 30 02` | 0/2† | 67108867/2 | 134217728/0† |
| 134217728 | `20 12 a8` | 67108864/2† | 134217731/2 | 201326592/0† |
| 201326592 | `8a 03 21` | 134217728/2† | 201326595/2 | 268435456/0 |
| 31805 | `21 8a 03` | 31802/2 | 31807/0† | 31797/0 |
| 31807 | `a8 30 12` | 31805/1† | 31806/1 | 31804/1 |

The first four owners form a chain through port pairs (10,8), (2,0), (8,10). Every other outgoing slot ends on an inert pair. The second component has only the (10,8) link. Each owner has the archived 30 internal seams. I formed the unweighted port adjacency matrix from those seams and the active joins, then computed all distances from each specified source. The successive shell sizes were **1, 5, 5, 2, 5, 5, 2, 5, 5, 2, 5, 5, 1** and **1, 6, 10, 6, 1**. Both recorded boundaries, all 15 distinct selected owner/neighbor rows and their raw first-sweep external bytes agreed with the certificate. The digest of the independently extracted strict rows, concatenated by rising identifier as a little-endian uint32 followed by all 48 original bytes, is `94b15e2a4dbddc124f830368f671f1f91bee19daa78fb9fe3410cbf5c31f7d78`.

## Exact cutoff for the receiver

At the nominated zero port charges, antipodal vectors give opposite generators in both triplets. Their sum and commutator vanish, so the local turn on either endpoint is the identity for every posted contrast. The six antipodal label pairs are (0,3), (1,2), (4,7), (5,6), (8,11) and (9,10). I checked both blocks on all 144 ordered pairs against the exact antipodal predicate. [Candidate seam generators](../../../../candidate.py)

There is also an exact positive test for every other pair on this host. At the active one-shot setting \(s=\sqrt2\), the first-triplet rotation vector, up to orientation, is \(-\pi[\sqrt2(v+w)+v\times w]/20\) for the two original golden port vectors. Its length is below \(\pi/2\) because each port vector has norm less than two and \((1+\sqrt2)\pi/5<\pi/2\). If this rotation axis were parallel to the Cartesian host, each transverse component of \(\sqrt2(v+w)+v\times w\) would vanish. All coordinates of \(v,w\) lie in \(\mathbb Q(\sqrt5)\), which excludes \(\sqrt2\). Thus both \(v+w\) and \(v\times w\) would have to be parallel to that host. They are orthogonal, so one would vanish. Equal lengths then force either antipodes or identical vectors. No golden port vector is parallel to the host axis, which rules out the identical case. Every remaining ordered pair therefore has strictly positive orthogonal-host click probability. The smallest value in a separate numerical evaluation of the 132 ordered active pairs was 0.05187290958. Shortest paths through the listed active links have positive first-arrival probability under the specified random booking calendar. [Finite front calculation](../front.py)

## Historical receiver records and scope

For each of the 18 directed gateway slots on the six component owners, I independently read the first-sweep formation byte at both ends. On the six inert boundary arms at the origin the archive contains 8 negative signs in 24 first-sweep visits. At the four arms of the historical component it contains 1 in 16. For example, owner 0 slot 0 and owner 268435456 slot 2 carry `f6` and `46`. Both low nibbles give \((+,-,-,+)\) in visit order while the upper nibbles store each endpoint's own polarimeter reads. On the active 31807/31805 link both ends recorded four negative signs. The internal records at 31807 were `000000000000000000` and `00c4211018c105`. Direct bit decoding gives the all-zero initial sector word and the port-3 reader pair (0,0), then (1,1). The historical archive prepared and read those comparisons. Propagation from the nominated separate single source is a finite prediction evaluated on the archived geometry. These records leave the unrestricted OW-30 matter-wave phase premise open. [Original formation experiment](../../../../../../experiments/mamenas_visser_formation/README.md) · [Record format](../../../../../../experiments/mamenas_visser_formation/reader.py)

I streamed all 4,026,531,840 original level-13 gateway bytes in the same pass as a SHA-256 digest and a 256-bin frequency count. Every byte contained two valid labels. Every ordered pair had the same global count as its reversed byte. The independent antipodal classification gave **1,597,247,424 inert and 416,018,496 active undirected gateways**, in exact agreement with the local census. The independently computed whole-file SHA-256 was `fc9303d5488b34aea2faf88ecaf02db0797c3b40474e468b4cccb4b1bf1f8e07`.

The packet's offline verifier reproduced its four-component summary. Its deliberate one-nibble mutation at 31807 failed the reciprocal-label check. My independent packed-source trace above covers the two level-13 sources.

| Reviewed item | SHA-256 |
|---|---|
| Independent USB strict geometry source manifest | `3c0b240ac4464afd9b82251b46a86c6622a87a8a281d0ad159b641413360f824` |
| USB formation manifest matching the checked-in original | `cf40777c39d08427a7d95b4b0033ec01a0f389860b6d8d13dd38b34235811061` |
| USB formation protocol | `f06bcb23ac369fc6e3c1d07d9b13cfeb32c106a70769fdebc2a915eb81947e04` |
| Local component certificate | `2d11eb90ea52d1f7021f7d333807a9bd846f9b0069cff9827b0226ef281ff1a2` |
| Local whole-file census | `81ef35a273141dce80a86fa129cf4cb6ef89e16c516b2fc916cd189ff1511a62` |
| Reviewed README | `f009b5eb70d6c7dbd3e0f99aa3cef1970940341b2bd80815806e898fa22c7612` |

Independent scientific review signed by Codex, neutral-release worker, 2026-11-29 UTC.
