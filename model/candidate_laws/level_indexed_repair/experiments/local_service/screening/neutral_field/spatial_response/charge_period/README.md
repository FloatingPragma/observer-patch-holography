# What survives 2,160 grants at one donor?

On a complete Level 0 opening, observer 7 counted **497 payments from station 2** when 28 received 2,160 grants. She counted zero on the blank. Yet when station 26 subsequently launched three single-grant probes, the two experiments gave the same 16-, 20- and 81-payment paths, including every final collector door. Together the probes reached every working station. The same paths will recur in both arms under any common sequence of subsequent single-grant probes. A funded interval can therefore be visible to an observer who lived through it even when all later paid directions are identical. [Plan](PLAN.md) · [Probe tickets](probes.json.gz) · [Opening and funded tickets](source-key.json.gz) · [Independent readings](readings.json)

## The five held preparations

**2a · Observer measurement.** One cold bank, seed 6266, placement 1, standard intake priority, starts at four residents per working station and clears to one. On independent copies, 28 receives the indicated number of grants and service clears again. Station 26 then launches one probe at a time on each copy until every station has issued. Every payment between workers has two notebook entries. Observer 7's credit advances once per incoming payment. Her credit at the first cut is 93 in every arm.

| Grants at 28 | Blind trial | Subsequent probe lengths | Receipts at 7 from 2 during funding | Final funded credit at 7 | Payments to collector during funding |
|---:|:---:|:---|---:|---:|---:|
| 0 | E | 16, 20, 81 | 0 | 93 | 0 |
| 1 | C | 88, 17 | 0 | 94 | 1 |
| 2,159 | A | 16, 5, 14, 9, 79 | 497 | 1,368 | 2,159 |
| 2,160 | D | 16, 20, 81 | 497 | 1,368 | 2,160 |
| 2,161 | B | 88, 17 | 497 | 1,369 | 2,161 |

**2b · Shared history.** The reader groups the probe windows using only local issue and receipt slots. It masks every payload and uses no funding, earlier books or absolute dates. Of the ten pairs, BC and DE agree throughout. In the 2,159 versus blank comparison the entire first flight agrees. At payment four of flight two, 31 pays 36 on the 2,159 arm and 18 on the blank. One grant versus blank separates at 26’s first payment, to 17 versus 37. The five collector totals distinguish even those past histories for which every later direction agrees. The independent reader verifies the original payload matches and the local balance of every working station when it opens the funded books. [Reader](check.py)

## Why the return is exact

**1 · Substrate.** The reciprocal three-door graph is grounded at the absorbing collector. Both funded arms use the same cleared opening whose last paid sides lead to collection. These properties are checked on this roster. For an integer difference of funded sources \(g\), the paid-door theorem says that the next issue sides agree everywhere exactly when \(L^{-1}g\) is integral. Equality of these sides and one resident per site determine every future directional single-grant path. Conversely, the first issue at each station in a covering train reads its original next side. An indefinitely repeated single-grant probe from 26 covers this finite connected working graph: 26 issues infinitely often, every cyclic door there is used infinitely often, and each working recipient issues again. This argument propagates to each finite working distance. Collection of each flight follows by the same argument, since an infinite uncollected flight would eventually use a collector door. [Full-turn theorem and controls](../TURNS.md) · [Signed-flow proof](../Turns.lean)

The reader solves the grounded system over exact fractions on the [earlier contact survey](../../../books-1879.json.gz) and verifies each inverse column by multiplication. At donor \(u\) the first positive return is the least common multiple of all reduced denominators of \(L^{-1}e_u\). It is **162** for sites 0–1, **2,160** for sites 20–31 and **6,480** for sites 2–19 and 32–37. At donor 28, site 2's coefficient of 497/2,160 alone requires the full period. At either period pair every one of the 114 paid sides gained exactly the predicted integer number of payments. At 2 each of its three doors gained 497 payments, including the door to 7. [Column orders and counted differences](readings.json)

**What this proves about charge.** Under addition of source programs, equivalence of cleared directional futures is exactly congruence modulo \(L\mathbb Z^{38}\). The 38 unit sources generate this finite group. Multiplying any source by **6,480** returns it to the blank class. This also makes every inverse representable by an ordinary nonnegative program. If a sharp real reading \(Q\) depends only on the class and adds when source programs are combined, then \(6{,}480\,Q(g)=Q(6{,}480g)=Q(0)=0\) for every source. The only such reading is zero. A cyclic reading can survive: the previously calibrated binary meter marked precisely the odd differences in all ten blinded comparisons. [Lean implication](FiniteCharge.lean) · [Binary-meter calibration](../../probe/fixed_sites/blind_meter/signed_parity.py)

**OpenWave scope.** The obstruction applies to additive real readings on these cleared directional futures. A measurement on a travelling product, a response to an independently calibrated field, or a reconstruction using earlier dated payments can distinguish additional facts. OW-01 still needs the connection from its finite charge theorem to the electric response of independently isolatable products. This experiment rules out one proposed connection on this specific physical preparation.

## Reproduce

From this directory, the first command uses only the probe archive. The second verifies both archives with the standard library. The third regenerates the records with the native law and compares their uncompressed contents byte for byte.

```sh
python3 -IBS check.py --blind-only
python3 -IBS check.py
python3 -B acquire.py
```

Run `lake env lean` on [FiniteCharge.lean](FiniteCharge.lean) from the RER `Lean/` directory to check the finite-period implication.

One counter also resolves what the returning probe directions have lost. At observer 7 the same 497 receipts accompanied doses of 2,159, 2,160 and 2,161. Together with the late probes they determine every integer dose difference at 28, including all ten held comparisons. [One-witness reconstruction and criterion for other source readings](PHASE.md)
