# Two round trips on one signed guide

**D1542 sends six writes apart. On the centred pulse the mean separation of its two successful returns is 6.001832 or 5.998154 writes, depending on the phase at D1543.** Both settings give the same blank timing table. The earliest two returns remain exactly six writes apart. Changing the relay reverses a real arrival statistic while the source, schedule and exchange law stay fixed.

[All-attempt rates](pulse_return.json) · [Replay](pulse_return.py) · [Operator checks](test_pulse_return.py)

## 2a · Two first returns on the same trial

Use the prepared E,D pair of [arrival_phase](arrival_phase.md), width 1/80, N=960. E on matched copies gives the [energy moment](../row_26/single_stop.md) in the supplied label calibration. Use D on the echo trial, with no read of E. The numbers name positions on the 3088-holder paths. Match the two local records at sweep 360. Both count continuing writes from there, even links first, then odd, including waits. Use fresh trials for the blank, the centred pulse and a translation by six sweeps. These are simulations.

* At writes 0 and 6 home D1542 independently chooses 1 or 2 fairly and interchanges it with 3. There were no 3s before the first send.
* At 1 and 7 relay D1543 checks for 3 and leaves it in place on a hit. At 2 and 8 multiply the amplitude of 3 there by the same phase λ, either +i or −i. Use three signed [port controls](port_pulse.md) with matched slots. The no-phase control uses λ=1.
* Home checks for 3 at 3 and, only on a miss, at 5. Call the first hit prompt or late respectively. Clear any hit immediately to 1. Repeat at 9 and 11. All misses preserve coherence between 1 and 2.
* Join the logs afterwards. Require both outward hits and both returns for the two-by-two timing table. Count every other trial as failure. No remote decision is needed during the run. Site address, phase alignment, matching and controls between writes are supplied.

The first outward hit certifies that the tag left home. The relay next faces away. A return needs another crossing of the original link, first possible at 3. A miss there precludes a hit at 4. Clearing a hit leaves no 3 anywhere on the accepted history. **Omit the second launch** and the two-prompt rate vanishes. Omit clearing as well and the same blank produces a false two-prompt rate 1/1024 from the old marker.

## Which part changes sign?

Write T=(I+iS)/(1+i) for exchange with swap S. A fair send succeeds with probability 1/2, tracing out the former home colour on that branch. The outward transfer contributes 1/2, the wait at the relay 1/2 and the return 1/2. The prompt probability per attempt is therefore 1/16 on every two-colour input. The phase on this path is global. The two-prompt probability is 1/256 even with back action.

Conditional on the outward hit, to return first at 5 the marker must either stay through 2,3,4 or move right, stay, move left. Both then cross home. The two paths have opposite amplitudes of magnitude 1/4 before the phase. They differ also in which pair of spectators exchanges at 3. Name the three spectator slots home, relay+1 and relay+2 after performing the other contacts at 2 with the relay link held. In their order let L and R denote T on the left and right pairs. The first path applies λR, the second L, up to the relative minus and common final operations. Thus
\[
 p_{\rm late}(λ)=\frac{1-\Re(λ\langle L^\dagger R\rangle)}{32}.
\]
The independent test constructs this overlap on the blank and all single-2 columns of the 24 positions D1530…1553, including coherences. These positions contain the backwards contact cone through 11. The replay propagates the surviving branches including the first return and reset before the second send.

For the joint all-attempt table define Δ = Pr(prompt,late) − Pr(late,prompt). In the first term the second launch follows a phase-independent prompt branch. In the second the second prompt costs exactly 1/16. Thus Δ(+i)=−Δ(−i) on every input here. Independent fair phase choices for the two episodes give the outer product of (1/16,1/32) with itself. For either fixed setting the conditional mean spacing is \(6+2Δ/\Pr(\text{both})\).

| Launch | E moment | Δ(+i) | Mean (+i) | Mean (−i) |
|---|---:|---:|---:|---:|
| Blank | 0 | 0 | 6 | 6 |
| Centred | 13.81219 | .00000808041 | 6.001832 | 5.998154 |
| Later | 13.98485 | .00000971705 | 6.002203 | 5.997781 |

Absolute error below .000004 per mixed cell resolves the sign on the centred pulse. No such experimental precision is assumed. Back action alone matters. At λ=1 on the centred pulse the single late probability falls from .00023638 to .00021720 on fresh copies at the two appointments. After a first prompt on the same copy the second late probability instead rises to .00025602.

## 2b · Clock implication

The two sends, two outward hits and two prompt returns span six local writes each on matched histories. The phase-sensitive shift uses actual first returns, unlike [separate terminal rates](../row_26/mark_echo.md). The common blank cannot determine even the sign of that shift. Assigning it to redshift requires separate control of the relay response and of the disturbance from the first trip. These records alone give no identification of proper ticks, comoving range or a common physical light cone. The single-guide result retains the [collective weight limitation](../row_26/mark_echo.md#2b--a-sharp-restriction-on-an-early-return-survey).

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.pulse_return` from the repository root.
