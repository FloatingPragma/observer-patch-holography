# Which light readings survive beyond the ten faces?

**The first two sharp comparisons survive. Neither cancellation receiver stays silent.** The missing face touches the measured source seam itself. Reinstating that face alone corrects the third count, yet misses a response by the fourth or fifth count. The paired receiver histories below use the [declared area-weighted chart](../../../../reciprocal_seam/SPEC.md#material-repair-and-booked-measurements) through 21 field steps.

[Selected gateway records and exact results](seam_extent.json) · [Simulation](seam_extent.py) · [Reverse propagation and controls](test_seam_extent.py) · [Original ten-face calculation](light.md)

## 2a · What each pair compares

Use the same two [Level 202 windows](inputs.json) and the order in each pair below. On matched copies compare the first holder's electric report toward the second, with and without the oriented primary source write, holding the remaining background common and applying no further drives. The other endpoint records the opposite sign. These are simulated follow-ups to the recorded contacts, with one declared free field step per comparison count. They are not subsequent observations in the primary journal.

All numbers in the next table are **in thirds of e**. Multiply by e/3 for charge units. The two signal pairs read 0 then 1/27. The cancellation pairs read 0 then 0. The zero-write controls in both windows remain zero through 21.

| Trial | Source pair | Receiver pair | First change from ten faces | Ten faces | Declared chart | First change from eleven faces |
|---|---|---|---:|---:|---:|---:|
| S0 | 1358954742–1358954748 | 1358954730–1358954733 | 3 | 11/81 | 32/243 | 5 |
| W0 | 1358956473–1358956478 | 1358956429–1358956431 | 3 | 0 | −1/486 | 4 |
| S1 | 3740017086–3740017087 | 3740017061–3740017069 | 3 | 11/81 | 7/54 | 4 |
| W1 | 3740018976–3740018979 | 3740019169–3740019180 | 4 | 0 | −1/8748 | 4 |

In particular, adding the opposite source face still gives zero on W1 at count four. All ten original faces are complete hexagons. The opposite source face has six corners on S0 and twelve on W0, S1 and W1. Its area must change with its corner count.

## 1 · How much of the source chart is needed?

The replay checks release `20261203-electric-seams-v1`, run `level202-r13952`, seed 2026120202, shot 0, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The mounted extraction checks source and receiver writings, bypass stocks, mutual slots, gateway decisions and certification. Each of 11,161 retained rows gives the owner offset followed by the three neighbour offsets in cyclic slot order. A negative sign on a neighbour means abstention. All retained owners pass the [native boundary check](../../../../reciprocal_seam/coupled/coupled_run.cpp) at byte 47. Only W1 uses any certified halo rows, 222 in all. They furnish chart data, never new reporting observers. A core-only replay already verifies all entries in both tables.

Trace every relevant directed gateway to the next cyclic slot at its destination. Join the two elementary faces across each abstention. Count **all** directed sides in the merged face for its area A = count/6, including those removed from the boundary. On enrolled seams sum the signed incidences C, orienting from the lower offset to the higher. Each boundary closes. Evolve exact differences with

    B' = B − A⁻¹ CᵀE/3,      E' = E + CB'/3.

Include both sides of each detector and drive seam, including the source hexagon's other five edges. Retain every complete face within ten face crossings of **either** set. Why is this enough? For a single electric impulse with zero initial magnetic difference, eliminate B. The electric response at step n is a degree-n polynomial in C A⁻¹ Cᵀ, by the recurrence

    E₋₁ = E₀,      Eₙ₊₁ = 2Eₙ − Eₙ₋₁ − C A⁻¹ Cᵀ Eₙ/9.

Each term connecting the source and detector at n ≤ 21 visits at most 21 faces with at most 20 crossings between them. Every visited face is within ten crossings of at least one end. Superposition handles the later writes. This proves independence from all unsampled faces **for these electric means and stops**. The tests reverse the face winding, propagate this symmetric recurrence from the receiver, and reconstruct the drives from the stock charges. A second check uses just radius six through count 13 and rejects every halo row.

## The direct and bypass controls

Copy the [two exchange schedules](light.md) on the same stocks. Initially include the measured source write. The direct exchange cancels it before the first field step, followed by eight waits. The bypass takes nine exchanges. At each comparison apply the write before stepping the field. The receipt gives the bypass minus direct electric means from zero through twelve additional free steps. At free step two, after eleven total steps, the readings in thirds of e are

| Trial | Ten faces | Declared chart |
|---|---:|---:|
| S0 | +.623010 | +.524273 |
| W0 | −.373859 | −.226816 |
| S1 | +1.166279 | +1.199886 |
| W1 | −.315975 | −.297319 |

The bypass on W0 and W1 passes through a receiver holder. The S0 and S1 bypasses are disjoint from their receivers. These are unconditioned arm differences. The vacuum noise, overlap, herald probability and numerical cosine witness in the original calculation involve nonlocal functions of the chart. The finite polynomial argument alone cannot transfer them. See the [separate route bound](route_bound.md) for the comparison possible without that spectrum.

**2b · Scope.** A count of silence can be caused by propagation, destructive cancellation or a missing face in the calculation. These readings give no calibrated proper-time delay, bending angle or gravitational response.

## Replay

From the repository root, run

~~~sh
b=model.candidate_laws.reciprocal_seam_v4.openwave.slice202.bosons
.venv/bin/python -B -m "$b.seam_extent"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$b.test_seam_extent"
~~~

For the bounded archive check add `--mounted` followed by the path of the run directory containing `manifest.json` and `material/`. The offline test pins the extracted receipt. The mounted check compares to the original data when its output is compared with that receipt.
