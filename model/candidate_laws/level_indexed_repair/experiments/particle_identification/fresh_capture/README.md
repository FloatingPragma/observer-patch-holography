# Paid work reaches a fresh receiver while the signed difference stays at the donor

Observer 20 received the **same ticket from 7**, then performed the **same paid task**, after sources with opposite calibrated ternary signs and after a fresh resident was supplied at 7. Without a resident, the same task cost 20 two grants. On the original source arms the entire selected signed difference remained at station 8 or 2, where an independent post-release challenge could still locate it. This is a capture and re-release of available work. The downstream ticket cannot identify which source furnished it. [Registered comparison](PLAN.md) · [Native tickets](books.json.gz) · [Scored local inventories](readings.json)

## What the observers saw

On a complete Level 0 sphere, 8 and 2 each start with one resident, ready to pay the empty receiver 7. Release one grant at 8 (sign +1), at 2 (sign −1), at 7 itself (fresh replacement), or nowhere. On the first two arms, 7 receives the grant-funded payment on its first receipt credit. On the replacement arm it has one resident before receiving any payment. Next give 7 one grant to release the captured work to previously empty 20. Finally give 20 one grant to buy a task at 33. Each step clears before the next grant. Stocks and directions are prepared, the usual opening source marks are retained, and every payment uses ordinary service. [Exact preparation](acquire.py)

| Source | Capture at 7 | 20's first receipt | What 33 sees from 20 | Entire signed change against the matched blank |
|---|---|---|---|---|
| 8 | 8 pays 7 | 7 pays 20 on 7's credit 1 | 20 pays on its credit 1; 33 receives on its credit 1 | +1 at 8 throughout |
| 2 | 2 pays 7 | Same | Same | −1 at 2 throughout |
| Fresh resident supplied at 7 | No receipt at 7 | Same ticket at 20; 7 issues on its credit 0 | Same | Zero throughout |
| Blank | No receipt | No receipt | No payment until 20 receives its **second** task grant | Zero |

The extra holding compared with the blank moves from 7 to 20 to 33 on the three occupied arms. The signs are fixed by the earlier roster calibration. The three receiving sites have stock coefficient zero for this ternary component. Their tickets transfer zero of that signed inventory even though they transfer one unit of work. For every one of the ten binary and eight ternary components, the source arm and the fresh-replacement arm have identical **local differences outside the source donor** at each of the three cuts. Other components can register common changes along the route. [Grounded inventory calibration](../../local_service/screening/neutral_field/probe/fixed_sites/blind_meter/README.md) · [Independent ticket and side verification](read.py)

On separate copies after delivery, give donor 8 one fresh grant. It pays **5** if 8 supplied the source and **7** otherwise. Donor 2 pays **13** if 2 supplied it and **7** otherwise. Thus the donor still has a measurable directional trace after the witness has performed the task. As a positive payload control, premark 8 with one copied source bit. The mark now reaches 7, 20 and 33 on exactly the same transfers. This establishes sensitivity to a carried message on these preparations. Reversing intake priority and aiming 20 at 23 in place of 33 reproduce the comparisons. The identification of the individual stock unit at re-release remains ambiguous: either the resident or its triggering grant could fund that outgoing payment. [Earlier resident-exchange control](../joint/resident/README.md)

## When could the entire calibrated difference follow one extra holding?

Compare two preparations differing initially only by one resident or grant at S, with identical ready sides. At a putative later cut suppose the only holding difference is one at T and **all** local additive differences outside T vanish. Include every working site, account for any outstanding tickets or draw the comparison at delivered cuts, and give the two preparations identical other funding. For a calibrated component with stock weight $q$ and side offset $b$, conservation requires

$$
q(S)=q(T)+b_T(h_{\rm full})-b_T(h_{\rm vacant})
$$

in that component. Here “full” and “vacant” name the initial source arms. Checking all ten binary and eight ternary components on the 38-site roster leaves **108 possibilities out of 12,654** for distinct S and T and the two final sides. Exactly the directed working adjacencies survive. In each case the full arm at T points back to S and the other arm is one side farther on. That pair of offsets gives the required identity because one T→S payment changes the local offset by $q(T)-q(S)$. The equality is necessary. It does not guarantee that a given preparation reaches that cut. A separate prepared Level 202 guide exhibits this kind of transient adjacent displacement at U's second receipt. [Enumeration](read.py) · [Level 202 paired cuts](../joint/rest_transfer/probe/README.md)

At **complete clearance** a distinct-site displacement of the entire 18-component signature with the sole extra holding is excluded on this roster. To see this, settle the common funding first and then admit the one extra unit at S. The finite order-independence theorem gives the same final working stocks and ready sides as the original placement in time. On this serial comparison the one surplus follows ordinary payments until collection or the first vacancy. If it ends at a different site T, that site was empty and the arrival fills it. T makes no additional payment, so its final ready side is unchanged across arms. Its local difference is then exactly the stock signature of T. The ten binary stock words already distinguish every S from every distinct T. Some difference must therefore remain elsewhere. This proof allows arbitrary initial vacancies and fixed common grant totals, on the same chart with its working collectors. It concerns capture in one working register, with no unaccounted apparatus change. Distributed travelling patterns and other physical observables require separate comparisons. [Order independence](../../../../../../paper/executable_observer_construction.tex#L495) · [All 38 measured stock signatures](../../local_service/screening/neutral_field/probe/fixed_sites/blind_meter/donors/README.md)

The earlier 37-donor comparison established a bound on identifying a parked signature from passive handoff records. The paid release and fresh replacement here test a different instrument. Neither comparison attaches the native ternary reading to ordinary electric charge. [Earlier passive measurement](../../moving_response/README.md)

Run `python3 -IBS read.py` to verify the 20 preparations, 40 donor probes and finite enumeration. With the native dependencies installed, `python3 -IB acquire.py` reproduces the archive.
