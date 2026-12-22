# Interval Echo vacancy returns on the level-202 sphere

Two simulated stations independently read **48 sharp vacancy launches per level** on the blank unit-filled host. The level-13 instrument uses the carrier links from the settled My Passport archive. The level-202 instrument uses the declared strict wide-address geometry, and every needed link agrees at 110 and 155 decimal digits. Each launch returns the vacancy address, including a reciprocal-gateway detector where available and an outside outcome. [Mass-blind protocol](PROTOCOL.md) · [All signed-load counts, bounds and exact moments](records.json.gz)

At half an exchange unit the level-202 return probability is **76.81–81.80%** on degree-five launches and **87.73–92.59%** on gateways. Across the twelve gateway launches the reciprocal-port arrival probability is **5.82–6.03%**, with all other destinations retained. Of the 48 matched address-prefix pairs, 16 have identical return moments through degree 40. Among the 38 pairs with matching native degree the largest half-unit return difference is 4.993 percentage points. These runs establish a local-geometry effect on detector records within the single-vacancy sector. The largest deviation of any of the 1,728 simulated count bins from its calibrated law is 0.000797 against a simultaneous 99% Hoeffding radius of 0.001233.

## Finite implications and boundary control

On this preparation the generator relative to the matched filled host is \(H=8\operatorname{diag}(2d-6)+(\operatorname{diag}d-A)/2\). Here \(A\) records native links and \(d\) is the full degree including contacts beyond the slice. Each owner has three distinct gateway ports, so \(d\) is five or six. The positive graph Laplacian gives \(H\ge32I\). At degree six the diagonal is 51 and the sum of absolute off-diagonal entries is 3; at degree five the corresponding numbers are 34.5 and 2.5. Therefore \(H\le54I\) on the **entire** one-vacancy sector at either level. The maximum possible line ratio is **27/16** with the specified host reference. With another common energy offset the 22-unit maximum line separation still holds. Enlarging the carrier alone cannot put the charged-family hierarchy within this one-vacancy sector when the reference stays fixed. Compositions with additional neutral dressings require their own spectrum and same-event detector. [Native filled-host energy reference and small-carrier tests](../lightest/README.md)

The slice retains full native diagonals and every link inside radius 20 of the twelve launch ports. A path from a launch to either enrolled detector that leaves the slice must travel at least 21 steps out and at least 20 back. Hence all integer moments of \(2(H-43I)\) through order 40 are exact on the whole carrier. The radius-21 replay reproduces them all. The largest measured slice has 1,036 ports. Centering at 43 gives \(\|H-43I\|\le11\). Taylor’s integral remainder on the imaginary axis bounds the maximum half-unit probability error by \(2\epsilon+\epsilon^2<1.36\times10^{-19}\) before outward binary64 display rounding, where \(\epsilon=5.5^{41}/41!\). Count sampling is reported separately. This calibrates the vacancy clock and strict refinement geometry on the independently prepared blank host. The settled written-collar experiment has a different preparation.

Reproduce from the RER root. The command compares with the saved count banks and exact integer moments.

```sh
DATA='/Volumes/My Passport/OPH Universes/strict-level13-seed20261126'
PYTHONPATH=.:../oph-model-sim:code/cosmology/screen_coherence \
  OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  ../oph-model-sim/.venv/bin/python -B -W error \
  -m model.candidate_laws.interval_echo.openwave.row_11_spectrum.wide_vacancy.measure "$DATA"
```
