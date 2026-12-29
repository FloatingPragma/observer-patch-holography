# Can the two measured residues disappear without another grant?

**No passive continuation after D’s first receipt can restore the signed reading to its original value at every station.** The statement holds even when every starting door is allowed all three orientations. It concerns the calibrated additive inventory modulo three on this charge profile. The independent control below **does** erase an adjacent pair with one ordinary payment. [Original optical books](books.json.gz) · [Deposit calibration](README.md) · [Finite checker](annihilation.py)

### The cut and the last payment

The original 1940 flight ends this part of its route with B → T → B → D. At D’s first receipt the changes relative to the original opening are +1 at T (32676884) and −1 at D (32676894). Actual price probes give D two units, so it can make one payment. All other stations hold at most one. With no further funding, a payment transfers this single available unit to a working neighbour, or it stops in a vacancy or collector. Observers can still read their old notebooks after clearance. Both optical circulation senses agree on all the previously used starting doors in the tested region. [Paid source and prefix](read.py) · [Related test for a pair at two new sites](free_pair.py)

A payment \(u\to v\) subtracts \(q_v\) from u’s signed account and adds it at v. A first completely zero cut must therefore end with a payment to one of the **36 stations with nonzero coefficient**. Immediately before that ticket, u and v must be the only stations with nonzero readings, \(+q_v\) at u and \(-q_v\) at v. The search allows every such last recipient, including T and D, wherever earlier work travelled. Because T and D have only neutral neighbours, erasing their initial changes requires **two receipts modulo three at each**, regardless of who paid them.

### Why there is a finite check for arbitrarily long walks

At working station u, receipts equal departures plus one if u is the endpoint, minus one if u is the launch station D. If the endpoint differs from D, erasure forces D to have paid \(3n\) times, with \(n\) uses per door. If the endpoint is D, it paid \(3n-1\) times. It still has two units there, and the next door leads to a working neighbour of zero coefficient. One more legal payment brings its total to \(3n\) without changing the zero signed reading.

The nearest collector is seven contacts from D. Successive uses of a directed edge enclose a use of its reverse, and the three outgoing counts at each station differ by at most one under cyclic service. Along a shortest collector path each forward count can therefore fall by at most two per step. Its final edge has count zero up to the proposed cut, so \(n\le12\). Between successive groups of three returns to D, a directed edge is used at most once, including a possible unfinished last group. Thus **12 bounds each directed count**, also in the original cut when the one-payment extension was needed. [Excursion and count proof](../../../charge/transfer/second/extension/MEETING.md)

For each endpoint the checker enumerates local count triples, requires the correct balance of work and zero signed change after including the original two deposits, and matches the two counts at both ends of each interior contact. It uses the 85 sites where this signed inventory can change plus two layers of working contacts, 148 sites altogether. Traffic may cross the outer edge of that region. With the used doors fixed, five endpoints survive pairwise consistency. With every door free, nineteen survive it. The complete search leaves **zero compatible count assignments** in both cases. A real chronological walk would give such an assignment. The conclusion does not require deciding which consistent count assignments would themselves be realizable. [Local constraints and search](../../../charge/transfer/second/extension/reunion.py)

### An adjacent pair that one payment really erases

Use B (32676891) and T on the same physical chart. On a quiet comparison opening, B and T each hold one unit and B faces D, its door immediately after T. On the active opening B faces a vacant T. Grant one unit to B. Both openings now have the same total stock. Price probes on independent copies recover the following holdings and next doors.

| Station | Quiet comparison | Immediately before payment | Immediately after |
|---|---|---|---|
| B | 1, door 1 | 2, door 0 | 1, door 1 |
| T | 1, door 2 | 0, door 2 | 1, door 2 |

Relative to this quiet comparison the measured readings are +1 at B, from its door, and −1 at T, from the missing resident. B’s issue byte `00` and T’s receipt byte `04` record the sole autonomous payment. Afterwards every active holding and ready door equals its quiet value. The two signed differences vanish. The same count verifier accepts the actual ticket and rejects the proposed clearance when it is deleted. Both physical collars reproduce it. This control prepares the initial difference against its own reference; it does not describe how the optical source made the T/D deposits.

Run `python3 -IBS annihilation.py` for the standard-library certificate. With the native dependencies, run `python3 -IB annihilation.py --native` to repeat the funded control on widths three and four. No physical electric charge, particle annihilation cross section, or outgoing radiation energy is determined by either comparison.
