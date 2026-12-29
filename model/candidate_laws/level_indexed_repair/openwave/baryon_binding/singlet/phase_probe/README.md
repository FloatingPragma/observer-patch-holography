# One receiver measures the sign of two projected amplitudes

Observer **32676893** (R) receives one target-financed payment and six reference payments. Changing only when the references arrive changes constructive interference into destructive interference. Two measurements predicted the sign and size on a third, withheld arrival for each of four reference programs. The measured ratios distinguish the two proposed sizes for a projected axis. [Plan](PLAN.md) · [Paid records](books.json.gz) · [Conjugate-axis follow-up](conjugate-books.json.gz)

The [port representation calculation](../representation/README.md) specifies two different predictions. For the named turns $Ry$ and $CRz$, the ratios of the two retained spatial components are $-\varphi$ and $+\varphi$, where $\varphi=(1+\sqrt5)/2$. On the candidate fundamental in the specified frame they are $+(\varphi-1)$ and $-(\varphi-1)$. We programmed a separate six-payment train for each. This tests the resolving power of a proposed detector on one observer’s clock. Choosing how the port turn acts on a physical product still requires that product to drive the detector.

## What the observers saw

Target U (32676887) starts with a previously measured shortage, neutral holding or surplus. It really pays relay P (32676882) on R’s receipt 1, 4 or 7 respectively. P uses that payment to send R a signal on credit 7, 9 or 10. With U blocked, P cannot forward. A different neighbour, W (32676868), supplies the reference pulses. R’s remaining credits come from its clock payer. For each fixed reference and shutter setting, R’s complete 34-credit science word agrees byte for byte across the three earlier target signs. [Source and stock calibration](../../../../experiments/particle_identification/joint/target_sign/transport/interference/README.md)

At the end of each exposure, W can compare its next two receipts on a copy of the detector cut. One comes from R and one from its marker, in opposite orders for above and below threshold. The 336 exposures gave **8,752 paid threshold reports** over two repair priorities. Physical collars of widths five and nine reproduced the same journals on the bounded Level 202 mounting. The entries below enclose threshold resolution and propagated calibration error. [Cold reader](read.py) · [All intervals](readings.json)

| Programmed ratio | Measured real part | Measured imaginary part | Forecast contrast at credit 9 | Recorded contrast at credit 9 |
|---|---:|---:|---:|---:|
| $+\varphi$ | [1.6128, 1.6474] | [−0.0369, −0.0157] | [1.7830, 1.8221] | [1.7850, 1.8151] |
| $-\varphi$ | [−1.6474, −1.6128] | [0.0157, 0.0369] | [−1.8221, −1.7830] | [−1.8250, −1.7949] |
| $+(\varphi-1)$ | [0.6088, 0.6313] | [−0.0070, 0.0117] | [0.6864, 0.7255] | [0.6950, 0.7251] |
| $-(\varphi-1)$ | [−0.6414, −0.6187] | [−0.0055, 0.0132] | [−0.7266, −0.6875] | [−0.7250, −0.6949] |

The smaller negative train misses its exact real target, −0.618034. The two spatial trains have a resolved imaginary component. Both discrepancies would be lost in a comparison of signs alone.

## How the measurement works

The mounted pickup adds the complex response to each accepted payment. On the same target, single reference pulses one or four R credits after the signal gave positive and negative contrasts respectively, as predicted by an earlier phase calibration at observer 2603. With both shutters closed, power is at most $10^{-8}$. The target alone gives [0.995, 1.005]. A control reads the **same** input, adds the powers from P and W separately, and preserves interference among the six pulses from W. It matches every single-arm measurement. Its held contrast lies in [−0.0150, 0.0151] in all four programs. [Earlier phase calibration](../../../../experiments/particle_identification/photon/resonance/README.md)

For pair, target, reference and blank powers define $J_s=P_{11}-P_{10}-P_{01}+P_{00}$ at signal credit $s$. A common additive background cancels. Let $t$ be the credit-7 signal amplitude and $x+iy$ the reference amplitude in units of $t$. Write $c_d+is_d=\bar z^d$ for the calibrated clock rotation. Then $J_{7+d}=2|t|^2(c_dx+s_dy)$. Credits 7 and 10 determine the two components and predict $J_9=(c_2-c_3s_2/s_3)J_7+(s_2/s_3)J_{10}$. The inference assumes equal coupling and a stable single complex mode. The pickup, threshold routing and reference schedules are supplied apparatus. The experiment establishes local optical discrimination. A physical qutrit, a common frame at other observers and the response of that qutrit to a turn remain open. [Other measurements of the proposed singlet](../README.md)

Run `python3 -IBS read.py` and `python3 -IBS cards.py` to check the archives and replay. Run `python3 -IB acquire.py` to repeat both collar acquisitions. [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=colour-phase)
