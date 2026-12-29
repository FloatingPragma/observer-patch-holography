# Three static modes arrive differently on one observer’s clock

**The same receiver and the same physical source batches that give static gains $1/2,1/4,1/5$ also resolve different arrival profiles.** On its 44th motor receipt, the receiver had collected 33 of the final 40 signed payments in the $x=2$ contrast, and all 20 in the $x=4$ contrast. After rotating the source by one ring station, the $x=4$ contrast reached −15 before settling at −10. Both readings reproduce on the complete Level 1 ring and the Level 202 mounting. [Original nonnegative source batches](../paid_modes/) · [Timed Level 202 books](level202.json.gz) · [Complete Level 1 books](level1.json.gz)

| Source, clock gate | $x=2$ | $x=4$ | $x=5$ |
| --- | ---: | ---: | ---: |
| Original, tick 44 | 42 − 9 = 33 | 40 − 20 = 20 | 42 − 27 = 15 |
| Original, final | 40 | 20 | 16 |
| Rotated one station, tick 29 | 25 − 10 = 15 | 12 − 27 = −15 | 17 − 27 = −10 |
| Rotated, final | 20 | −10 | −16 |

The Level 202 catcher 32670726 receives science payments from 32670721 and ticks from 32670723 through different inlets. Its first motor receipt triggers each science offer. The table subtracts actual cumulative counts from two separately funded, nonnegative lobes of the cosine. At $x=2$ and $x=4$, each lobe receives 160 grants. The motor has a separate, fixed 480-grant reserve and delivers 160 ticks even on the blank. Its other two payees are held. All collectors keep their deposits. Removing the motor **entries from the analysis** recovers every earlier ordered science book on Level 202. [Service and trigger records](acquire.py) · [Independent ticket check](read.py)

The apparatus runs a fixed scan, services up to three ordinary jobs per eligible ring payer per scan and holds the same collector stations as the original batch experiment. The table uses the motor first in each scan. Putting it last, including reversing the six science payers, reproduces the two discrimination results at ticks 43 and 28. With the motor limited to one purchase per scan its cyclic door pays the catcher every third purchase. The two comparisons persist at ticks 16 and 11. These are received motor ticks under specified service permissions. Their periods in seconds are uncalibrated.

### A diffusion prediction that needs no clock conversion

Let $C_x$ be the signed count by a gate and set $R_x=1-C_x/C_x(\mathrm{final})$. A linear homogeneous diffusion with modal decay rate proportional to $x$, common source timing and time-independent readout gain predicts $R_x=\mathbb E[e^{-xT}]$. Here $T$ can have any common distribution of nonnegative elapsed ages, absorbing the unknown time unit and common timing jitter. For $y>x>0$, monotonicity gives $0\leq R_y\leq R_x\leq1$ and convexity gives $R_y\geq R_x^{y/x}$. On tick 44 the measured $R_2=7/40$ requires $R_4\geq49/1600$ under this model. Its measured value is zero. A common separable arrival envelope also fails because the normalized residuals differ. With the held rotation $R_4=-1/2$ on tick 29, outside the range of any positive mixture of decays for that mode alone. In the rotated $x=4$ record, successive motor bins contain 15 units of negative contrast and 5 units of positive contrast. The opposing contribution is exactly one quarter of the total variation. Each individual unsigned collector count remains nondecreasing.

**A control identifies an early source of nonlinearity.** Doubling all offered funds doubles all three final contrasts to 80, 40 and 32. At motor tick 12 the three unrotated contrasts are still 8, 4 and 4 at both doses. In fact the six ring books through that gate agree byte for byte for every matched lobe and source rotation. By then each station has had at most eleven science scans and could spend at most 33 grants. Every initially funded site received at least 40 and hence could afford three jobs on every scan through the gate. Doubling its surplus leaves those issues unchanged. Initially unfunded sites then receive and forward identical payments by induction. The clocked measurements exclude the specified linear diffusion and shared-envelope interpretations of these batch readings. Finite service capacity already explains the early dose response. A wave pole, a carrier frequency and photon identity require additional measured premises. [Static positive-spectrum implication](../README.md) · [Independent timer on the single-packet returns](../../return_spectrum/independent_clock/README.md)

The [one-grant control](../one_grant/README.md) measures temporal asymmetry with every launch isolated. It puts each source through the same 320 opening door configurations.

Run `python3 -IBS read.py` to verify all 89 arms per level. Run `python3 -IB acquire.py` in the project environment to replay the native acquisition.
