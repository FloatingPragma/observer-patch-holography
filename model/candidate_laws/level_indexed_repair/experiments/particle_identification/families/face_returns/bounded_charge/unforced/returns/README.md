# One unassisted work unit leaves three signed records at rest

On the ordinary bounded Level 202 opening with seed 1480, **one moving unit produced a pair of opposite ternary readings and then three equal readings, with no further funding**. On its next trip the unit travelled elsewhere. The three local records stayed in place until collection. This gives an observer a way to distinguish the work that moved from the signed readings left at the stations. [Original flight and endpoint prices](../../../../../propagation/ordinary_front/single_issue/absorbers/recombine/circulation/natural/README.md) · [Ternary meter](../../README.md)

## What the four observers measured

Take the first of three successive visits of the sole surviving surplus to station 3048 as the reference for this comparison. At its credit 769 it could pay its next job without a grant. The other three stations each needed one grant. The ordinary payments then followed 3048→3227→3048→2877→3048→3225→3046. On independent copies at each gate, challenge every panel member to pay its next job, funding only after a refusal. The bill gives the stock difference; the witnessed outgoing door gives the local hand term of the previously calibrated ternary inventory. Every science transfer has a matching payer and payee ticket. All numbers below are *changes* relative to credit 769 in the same four-station panel.

| Observer gate | Station with the available work | Signed changes at 3048, 3227, 2877, 3225 |
|---|---|---|
| 3048 credit 769 | 3048 | 0, 0, 0, 0 |
| 3048 credit 770 | 3048 | +1, −1, 0, 0 |
| 3048 credit 771 | 3048 | −1, −1, −1, 0 |
| 3225 credit 760 | 3225 | 0, −1, −1, −1 |
| 3046 credit 808 | 3046 | 0, −1, −1, −1 |
| 3432 credit 1380, after the eighteen-contact shortest passage | 3432 | 0, −1, −1, −1 |
| After the last working unit pays the collector | No working station | 0, −1, −1, −1 |

**1, 2a, 2b.** Through 3225’s receipt 760 every intervening transfer stayed inside the panel. The local contribution of one more stock unit is zero at 3048 and −1 at each neighbour on this meter. Each outbound payment advances 3048’s door contribution by +1 modulo three; a return adds zero there. After the third outward payment the mobile unit leaves the panel. Each neighbour keeps its signed difference but requires one grant to do its next job. The full walk and paid probes at eight gates verify retention through the later circulation at 639 and the final collection. A closed four-station account determines the total difference even without access to a simultaneous external clock. [Bilateral history and meter purchases](trail.json.gz)

### Which electric-charge interpretation does this decide?

If each displayed +1 always represents the same real charge increment $a$, each −1 the same increment $b$, and the four meter differences exhaust the charge change on the closed panel, conservation gives $a+b=0$ at credit 770 and $3b=0$ at credit 771. Hence **both increments must be zero** under this interpretation. The result follows with the same mobile stock at the same station at all three of those dates. A common additional intrinsic charge on that unit cancels. The finite implication also propagates upper bounds on unmeasured residuals in the two balances. These are conditional charge bounds, not measured uncertainties on an electromagnetic field. [Checked real-charge implication](RealCharge.lean)

The ternary meter itself conserves charge modulo three. A finer meter could distinguish two units of positive electric charge from one unit of negative charge despite both giving the displayed −1. The conserved integer assignment $(+2,-1,-1)$ is one possible lift of the three equal residues; its permutations give other assignments. A separate electric interaction would have to select among them and identify where its charge travels. Three entries carrying the same residue establish neither three species nor three rest energies.

## Which directed prices respond?

Against the quiet standard at the **first sole-surplus cut** of each seed, the same holder registered all three signed values on 13 of 16 enrolled natural tails. This uses a fixed meter, not a search over meters per seed. In the three examples below we purchased each specified outgoing job separately. Hold the other stations fixed and finance only the payer. Its three directed prices are a cyclic permutation of (0,1,2) when the extra unit is present. Immediately before it arrives all three prices are one higher. On seed 1480 the local signed value is unchanged by the arrival, even though the job-price change is measurable. In the other two cases the signed reading jumps by +1 or −1 on arrival and remains there on the next departure.

| Seed and holder | Three local receipt dates | Local ternary readings at the dates | Increment on arrival, then on departure |
|---|---|---|---|
| 1477, station 651 | 1637, 1638, 1639 | +1, −1, 0 | +1, 0 |
| 1480, station 3048 | 769, 770, 771 | 0, +1, −1 | 0, +1 |
| 1481, station 1500 | 1702, 1703, 1704 | −1, +1, 0 | −1, 0 |

At 3048 the three ordered job bills on arrival are (2,0,1), (1,2,0), (0,1,2). Subtract the third door bill from each of the first two. The resulting points (1,−1), (1,2), (−2,−1) have determinant 9 after subtracting the first point. A single scalar source with fixed offsets and gains for each contrast would put them on a line; a common work cost varying by visit cancels. For the specific labels 0,+1,−1, adding the latter two price vectors and subtracting twice the first gives (−3,+3,0). A fit with fixed per-door offsets and slopes, plus arbitrary visit-common costs, requires errors of at least 3/4 grant in some raw price. These are witnessed directional purchase prices. They supply neither an independent electromagnetic drive nor a recoil measurement. [Directed bids](books.json.gz) · [Enrollment and controls](PLAN.md)

Run `python3 -IBS read.py` for the calibrated profiles, census and bilateral checks. In the native environment `python3 -IB acquire.py` reproduces the three bid series and `python3 -IB trail.py` reacquires the full seed-1480 history and eight four-station panels. From the RER Lean project run `lake env lean` on the absolute path to `RealCharge.lean`.
