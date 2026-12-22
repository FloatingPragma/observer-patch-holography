# Offline replay of exposed Row 9 records

The reader independently reconstructs the source contrasts from archived finite-model inputs. The guide lengths are 23 and 45 dimers. There are two exposed holds, two apertures, a native full-duty calendar and a mobile half-duty contrast. The stock-and-clock comparison also covers the independently prepared exchange-product bath. [Development design](../confirmation/README.md) · [Parent instrument](../parent_preparation/README.md)

| Comparison | What the replay calculates |
| --- | --- |
| Rail and exchange herald | Read all four calibrated meter histories. Reconstruct the vacuum probability interval for each physical source arm from its unnormalized weight and squared exclusion allowance. The exact instrument supplies one half per exchange sign. Apply the native instrument error to each event interval before comparing the excited parent with cold and cut. The lower excesses are 0.0007902537807 and 0.0002028230673 per original start. |
| Whole positive clock grid | Merge the disjoint four-register Fourier outcomes by label. For each of eight setups per length, use the unnormalized parent-read mass and the archived off-light and opening amplitudes. Both stocks and aperture choices resolve positive excess on 23 dimers. The 45-dimer raw response stays positive while every lower attributed light weight is zero. Both lengths resolve at the antecedent label. |
| Signed aperture | Restore the lower-parent mass and the joint neutral vacuum/probe return for both mouths. Validate the separate signed clocks, reject charged events in the neutral vacuum tag and compare with the isolated mode and injected detector standard. The half-duty comparison retains motion and both signed branches with its ordinary energy above the light cutoff. The separately corrected upper-far outcome is unresolved on the 45-dimer \(9n\) arm. The summed far signs remain positive. |

The parent- and far-signed gates recompute two kinds of statements. Nominal finite-model probabilities are bounded by their stated arithmetic and physical allowances. For the archived simulated counts, the reader inverts the directed Bernoulli Chernoff bound with the declared 99% familywise budget. The full replay uses Clopper–Pearson intervals. The two calculations give the same dispositions on these data; their numerical margins can differ. The broad-grid comparison uses calculated probability laws.

The source tapes remain outside the small headline input. The extractor checks the three exposed tape digests from the [development record](../confirmation/development.json) and matches the native short-guide archive to the parent meter receipt. It keeps primitive branch probabilities and counts, calibrated modes, amplitudes and error terms. The readout takes its results from those values. It imports Python standard-library modules only.

~~~sh
python -IBWerror read.py
python -IBWerror read.py --self-test
~~~

The self-test removes the accepted vacuum weight on one herald and on one aperture comparison while leaving the aperture’s neutral charge denominator fixed. The affected scientific gates must fail. A caller can use `check(directory)` on a directory containing `inputs.json`. Given the three full local exposed tapes, `extract.py` recreates that file byte-for-byte. [Compact inputs](inputs.json) · [Extractor](extract.py) · [Replay](read.py)
