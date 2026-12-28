# A probe-only measurement of signed source inventory

The binary and ternary readings together exclude a remainder-free equal split of a signed native unit. A fresh hidden-source test extends the calibration to every working donor. [Signed obstruction and physical premise](SIGNED.md) · [All 38 donors](donors/README.md)

On a complete Level 0 sphere, 28 observers correctly reported the **signed net inventory modulo three in 76 of 76 hidden-source trials**. They pooled their own paid door readings before and after the source operated. They received no source-era records, source addresses, dose menu, initial door settings or elapsed times. The native source could be blank or could fund several places at once. Each series used one bank continuously. [Registered preparations and controls](PLAN.md) · [Blinded probe books](books.json.gz) · [Independent scoring](check.py) · [Collider replay, fifth frame](https://ldc.floatingpragma.ai/?view=openwave&experiment=fixed-sites)

## What the observers measure

Start with one resident at each working site. Station 26 funds one additional unit, lets it clear, and repeats until every enrolled observer has issued a ticket. Each observer retains its **last paid side**. Its next side at this cut is one step farther around its three doors. Allow the unknown source program to operate and clear. Station 26 now sends a second train. Each observer reports its **first paid side**, which was its ready side at the hidden source's clearance. Incoming tickets alone never turn a door. The apparatus supplies the separation into probe and source windows. The two probe readings use each reporter’s local issue order.

For each reporting station compare its calibrated offset at these two sides. Sum the changes modulo three using the earlier fixed orientation. A ticket from $u$ to $v$ changes the payer’s offset by $q(u)-q(v)$. The opposite stock change cancels this during ordinary service. Summing over all stations leaves only the externally admitted weights. At both cuts the stocks are one everywhere and the collector has weight zero, so the measured change equals $\sum_u q(u)n(u)$ for arbitrary nonnegative hidden grants $n(u)$ on the roster. Multiple source events can contribute to the same reading. [Inherited calibration](../../verify.py) · [Finite implication and coverage proof](Scan.lean) · [Meter inputs and algorithm](meter.py)

The 38 working sites are connected. The most distant of the 28 sites with varying ternary offsets is five working contacts from 26. After $3^5=243$ probes each must have issued at least once, whatever its initial door. To see the bound, consider a shortest working path. Every three issues pay each side once. Every surplus received at the next working station must be issued by clearance. Repeating this argument along the path gives the bound for its last station. All 38 stations are within six contacts, giving 729 as a sufficient bound for the larger panel.

## Held results and a short-scan control

Openings 6200 and 6251 each ran under two receiving priorities. The first 36 hidden programs stopped their scans at coverage of the 28 ternary reporters. The further 40 stopped at coverage of all 38 working sites so an independent parity meter could use the same records. Each scan took **2–9** probes. Obtaining all 38 reports required additional probes in 24 of the 80 extended scans. The verifier matched both ends of 12,338 working probe tickets and counted 450 outbound collector tickets in the extended series. Sixteen of its blind ternary answers were −1, twelve were zero and twelve were +1. [All scored readings](readings.json) · [Withheld source receipts](sealed.json.gz) · [First series](support-books.json.gz) · [First series source receipts](support-sealed.json.gz)

| Source revealed after scoring | Ternary reading | Selected parity bit | Combined residue modulo six |
|---|---:|---:|---:|
| Blank | 0 | 0 | 0 |
| One unit at 22 | −1 | 1 | 5 |
| One unit at 28 | +1 | 1 | 1 |
| Two units at 28 | −1 | 0 | 2 |
| One unit at each of 22 and 28 | 0 | 0 | 0 |

The combined residue distinguishes one unit at 22 from two at 28 when their ternary readings agree. The joint source and the blank cancel in the selected projection. Other measured binary components distinguish them. For this additive observable an input of residue $+1$ or $-1$ cannot give two equal product residues with zero unaccounted remainder, since twice any residue is even. Applying this to ordinary electric charge would require identifying the physical charge observable and its unit on isolatable products. [Combined reader](signed_parity.py) · [Parity and ternary controls](signed-parity.json)

With only the last pre-source probe and the first post-source probe, every enrolled trial lacked at least one needed ternary report. The separately prepared 6200 control shows physical ambiguity even with the **entire** pre-source train. Blank, one unit at 22 (−1), and one unit at 8 (+1) yielded byte-for-byte identical tickets at **all 38 stations** on the first post-source probe. Among blank and all 38 single-site grants there were twelve distinct probe books, five shared by different signs, under each receiving priority. A resolver that uses only those short records must give the same answer for these alternatives. [78 native controls](short-books.json.gz) · [All indistinguishable source groups with different signs](short-readings.json)

Use `python3 -IBS check.py --blind-only` to print the forecasts without opening either source key. Run `python3 -IBS check.py`, `python3 -IBS signed_parity.py` and `python3 -IBS short_control.py` to verify the records. With native dependencies, `python3 -IB acquire.py` and `python3 -IB short_control.py --acquire` reproduce the two series and the matched controls. [Native acquisition](acquire.py)
