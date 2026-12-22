# Can two seam bookings carry a conserved colour-centre read?

Each of two disjoint 500-sweep windows forces **all 60 mixed-face readings to zero modulo three** for a shared reader with access to the last two eight-shot bookings of each seam. The test covers every function of the ordered 16 bits. It uses the observer records and cycle cancellation, with no fitted decoder or independence assumption about the dates. [Executable replay](history_triality.py) · [Recorded cycle witnesses](history-triality.json)

## Input available to each reader

The 10-million-cell formation keeps both original comparison banks and terminal clicks. The centre and its three neighbours give 480,000 independently replayed comparison bits on unlike-sector seams and 96,000 original detector bits. On a seam with unlike sectors, orient the reading from clear to marked. Reversing that orientation negates the output. Seams whose labels agree give zero because both orientations have the same input. In addition to the endpoint labels, the common decoder can use both complete eight-shot bytes in chronological order. A mixed face has two unlike seams with opposite signs in the oriented face circulation, so its oriented sum is the difference of two decoder outputs. [Source and byte checks](../archive_colour_families/README.md) · [One-booking precursor](README.md#can-the-original-eight-shot-seam-records-carry-a-protected-cubic-flux)

The closed-screen rule P6 requires an oriented shared seam field. On a closed cell each seam is counted twice, with opposite signs. This experiment asks whether such a reading can give a nonzero conserved colour class on a fixed face of these four cells. Each face can have its own constant, and the same decoder is applied at all tested seams. Only the residue modulo three matters for a colour-centre assignment. [Finite shared-seam condition](../../../../../../code/defect_particle_classes/PROOF.md) · [Centre characters of the committed representation](../../../../../../Lean/Screen/Z6Descent.lean)

## What the records force

Call the two history indices at a dated face $a,b$. If the face reading is conserved, its repeated records imply $g(a)-g(b)=c_f \pmod{3}$, with a separate constant $c_f$ for each mixed face. Each dated pair is an oriented edge between history indices. Adding those equations around any cycle telescopes the decoder values. The remaining coefficients of the face constants are determined entirely by the archived addresses and sign histories. A nonzero conserved face read is possible only if the cycle equations admit a nonzero constant.

| Window | Dated comparisons | Distinct ordered byte pairs in the comparisons | Rank on the 60 face constants |
| --- | ---: | ---: | ---: |
| Sweeps 1–500 | 29,940 | 23,951 | 60 |
| Sweeps 501–1,000 | 29,940 | 24,070 | 60 |
| Sweeps 1–1,000 | 59,940 | 39,262 | 60 |

The receipt retains 60 explicit signed cycles per window. A separate elimination rebuilds their coefficients from the addressed archive records, checks cancellation at every history index and verifies rank modulo three. Histories absent from a window need no interpolated values. A supplied persistent seam read of $+1$ on (0,1) produces conjugate face readings on (0,1,5) and (0,1,7), with the total still zero. Reversing the supplied seam interchanges those readings. This control adds a persistent link value outside the two-byte decoder and verifies sensitivity to the conserved colour class this decoder fails to supply.

The shared calibration matters. Testing each face alone across all 1,000 sweeps forces zero only on ports (2,4,11) at row 7,940,493. For each of the other 59 faces the one-face cycle equations admit a nonzero constant, so a decoder fitted to that one face could advertise a spurious class. A travelling excitation or an instrument carrying an independent persistent link, geometric frame or deeper history has a different domain. The measured comparison leaves such a source-linked triality assignment and the emitted colour action open.

From the research root run `.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.lean_10m_evidence.history_triality`.
