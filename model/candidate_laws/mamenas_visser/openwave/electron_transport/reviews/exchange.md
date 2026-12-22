# Independent check of charge-one exchange

I decoded the delivered charge and final SWAP directly from the raw route ledger. For each start I applied every preparation gate, followed both possible crossed sign branches on all three hops, and checked the conservation of completed and refused starts. Both directions and both stations pass on all 22 sources. This check reads the compressed counts with standard-library Python and uses no acquisition or primary replay functions. [Independent count decoder](exchange_check.py)

| Prepared charge-one objects | Negative transported-frame comparison | Completed exchanges |
| --- | ---: | ---: |
| Same original clock, independent copies | 0 | 11,810,965,369 |
| Common filled host | 334,096,431 | 334,096,432 |
| Two independently filled hosts | 5,952,378,760 | 17,857,145,779 |
| Symmetric calibration with matched marginal | 0 | 334,089,897 |
| Two equal holes | 0 | 334,096,829 |

The clock intervals overlap between common, independent and symmetric hosts in all 176 comparisons of individual objects. I separately checked 352 park/exchange Ramsey pointer outcomes in two quadratures. Distinguishable path records remove interference. The matched coherent pointer resolves the applied calibration phase. The conditional physical exchange sign and the Ramsey visibility are separate measurements.

For two qutrit orbitals the SWAP operator F has partial transpose equal to three times the projector onto the normalized maximally entangled vector. If the measured negative probability is p, the expectation of the partial transpose of the pair density on that vector is (1−2p)/3. The sum of the magnitudes of its negative eigenvalues, the entanglement negativity, is at least (2p−1)/3. Applying the conservative simultaneous 99% lower bounds from the raw occupied-route counts gives negativity at least **0.30911** at every one of the 88 tested common-source, laboratory and direction combinations in the transported frame. The bound accounts for binomial counting and is conditional on the calibrated qutrit comparison and admitted source. A separately prepared, matched one-core source changes the very same recorded event.

In the calibrated vector chart the negative projector also equals the total-angular-momentum one projector of the two spin-one orbitals. This is a physical preparation-level two-body conclusion in the candidate model. A half-integer single-excitation representation and the required exchange law on independently identified objects remain open. I assess OW-06 and OW-07 as Open. [Charged exchange study](../../row_07/charged_exchange/README.md)
