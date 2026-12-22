# Can the load census give a rest energy in Unison Loom?

**2a · The equilibrium reading fails on the four 320-home runs.**
The observers see many removable pairs at opening and none after
44 to 165 writes. No common stationary population in the
[tested class](../../archived_laws/unison/PAIR_INVENTORY.md) explains both readings
well. An independent comparison uses only contacts on each seam.
Loom is a candidate. The final law is open.

[Reader](inventory.py) · [Other endpoint check](test_inventory.py)
· [Preparation](law.py) · [Deliveries](manifest.json)

## 1 · Active histories through settlement

Compare receivers 0 and 79 on L1 and 0 and 319 on L2, counting
each shared report once. Use all eight complete bookings. The
manifest SHA-256 is
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
Each label counts three local appointments. Delivery, sealing and
any physical interpretation of elapsed time stay outside the count.

| Run | Q | Initial pairs | Writes | Stationary p bound | Holds at 11 | R excluded through, zero bias | Free bias |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| L1-6092 | −1 | 9 | 25 | 0.02164 | 2,644 | 26 | 0 |
| L1-7092 | 5 | 9 | 6 | 0.02280 | 519 | 5 | 0 |
| L1-8092 | 2 | 13 | 18 | 0.001015 | 1,679 | 21 | 0 |
| L1-9092 | −4 | 11 | 9 | 0.005742 | 821 | 9 | 0 |
| L2-6093 | −2 | 46 | 165 | 4.444e−14 | 75,563 | 1,006 | 68 |
| L2-7093 | 2 | 44 | 87 | 1.799e−13 | 38,951 | 495 | 37 |
| L2-8093 | 8 | 40 | 66 | 1.073e−10 | 28,764 | 336 | 0 |
| L2-9093 | −9 | 41 | 44 | 5.474e−11 | 18,735 | 214 | 0 |

## 2a · What the controls distinguish

The stationary comparison permits arbitrary dependence across
writes. Even allowing any positive log-concave weight per
assignment as a function of pair count, all four L2 bounds are
below \(1.08\times10^{-10}\). The smaller samples have much less
power. The preparation's own ratio \(R=25\) gives individual
first-hit bounds below \(1.27\times10^{-33}\) at L2.

At the contact level there are 171 losses and 162,013 holds
on L2. No pair is produced. The last two columns use a log
threshold of seven **separately per settlement**, allowing any
opening. At R equal to 25, allowing a fixed signed bias on each
seam gives lower log scores of 9.73, 8.29, 0 and 2.66 respectively,
rounded down. The third settlement never loses pairs in both
directions on the same seam. The fourth supplies too little
evidence. The two tests reuse the same data.

One-way repair is already in the rule. Reading the initial
degeneracies or the absence of reverse events as a thermal price
would assign an energy without measuring heat, reverse work or
temperature. An unknown time-dependent drive remains possible.

Run `python -m model.candidate_laws.unison_loom.inventory` from the root.
