# What a conserved overlap source must include

On the native two-head source, changing the shared correlation changes regional entropy while preserving both ordinary energy and head population. Every conserved reading confined to those heads is blind to this contrast. A physical source therefore needs the transport and interaction records of the surrounding material. Averaging the full modular reading over a long native flight makes its rate small, but fails the ordinary-calibrated collar comparison and depends on remote probe preparation. [Finite proof and native blocks](commutant.json) · [Waiting-window records](results.json) · [Source and controls](DESIGN.md)

## The measured quantity

The source is the retained faithful preparation on the native 80-cell board. It has a reversal flag and two head coins, with full block density X. Observers determine K = -log X by independent reference tomography and retain all reversal and Pauli outcomes. Source variations are the existing ordinary unread sign measurement and independent-partner replacement, each compensated by the right rotation fixing the radar volume. The head entropy derivatives are 0.409453394 and 0.231106198 nats per signed transfer. They are calculated from the full register. Both variations preserve the number of contrast-two heads; counting heads supplies neither value.

The waiting instrument chooses a fresh exchange-exposure interval uniformly in [0,T], lets the native probe and source evolve freely, then reads that same K. The interval is the existing native exchange calibration, without a spacetime proper-time interpretation. The observable is

    A_T = (1/T) integral_0^T exp(iHt) K exp(-iHt) dt.

This is an average of readings. It is distinct from the entropy of averaged records and from minus the logarithm of an averaged density. The source reference and K are frozen throughout the comparison.

The deposited complete instrument randomizes a parity-tagged product Pauli term of K. Its three terminal outcomes are -1,0,+1; a parity mismatch gives zero. The cost multiplier is fixed by the absolute Pauli coefficients of K. Every outcome is retained. The probability tables cover the reference and finite nearby ordinary/collar preparations on each waiting window. Computed probabilities are model calculations, without a physical laboratory acquisition or an independent shot bank.

## Exact native conservation test

In each reversal block and for each mobile load, the marked orbital blocks of the native Hamiltonian expose every matrix unit of the left and right head coin. An operator acting only on the heads commutes with this complete flight only if it commutes with both matrix algebras. Their products generate the entire four-dimensional coin algebra, whose commutant is scalar. A block-diagonal conserved head reading is consequently scalar per reversal sector. An independent-partner variation fixes both sector weights, so its response is zero.

[commutant.py](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/code/matched_einstein_limit/native_overlap_stress/commutant.py) checks every non-scalar orbital block against the integer native generator and verifies the rational constraint rank 15, leaving only the identity. The blank-contact changed law has rank zero and retains all sixteen head operators. The proof applies to conservation on the entire declared mobile sector. It does not assert that regional stress is separately conserved without a boundary flux, or exclude a coarse-domain conservation estimate.

The [existing spatial extensions](../source_implication/dressed_charge/TRANSPORT.md) conserve arbitrary parity-block head operators and allow opposite collar-current signs at the same parked and ordinary-current calibrations. The full first-law K used here differs from that study’s collar logarithm; its extension construction accepts either operator. The head-only theorem and the waiting criterion do not exclude those extensions.

The native modular-current operator i[H,K] is supported at the marked contacts and is nonzero. The finite waiting average satisfies

    i[H,A_T] = (K(T)-K(0))/T,
    ||i[H,A_T]|| <= (max spectrum K - min spectrum K)/T.

These identities identify the additional transport observable. They do not identify its coupling to a geometric stress tensor.

## Finite waiting windows and errors

The six windows are 0,16,256,4096,65536 and 1048576 in the original exchange-exposure units. Ordinary-only calibration is tested against the held collar derivative with a cross-multiplied residual, without division by a small ordinary response. The source, original launch mixture, frozen analyzer and source entropy are the same for both species. Two remote launches test whether the completed reading acts only on the unchanged source heads.

The finite-window generator error is enclosed a posteriori by dyadic spectral residuals. [spectral_certificate.py](spectral_certificate.py) splits each dyadic eigenvector into four 13-bit limbs. Every integer dot-product partial sum fits exactly in binary64. Error-free TwoSum accumulation gives Frobenius bounds on the Gram and eigenvalue residuals. Polar correction and Duhamel's formula propagate them through the full waiting interval. The separate kernel and matrix-arithmetic bounds retain the numerical-library assumption stated in the receipt. An interval Taylor enclosure of exp(-K) bounds the frozen reference reader’s logarithm error below 1.3×10^-14; the retained numerical allowance is 10^-10. The [source certificate](source_certificate.json) additionally encloses the original reference, its logarithm and both compensated source directions. It permits trace-norm speeds 999 and 299 from the registered rotation bounds. A physical proper-time calibration is a separate premise.

No exact smallest nonzero spectral gap or infinite-time convergence claim follows from clustered floating eigenvalues. The formal spectral pinching result applies to an independently identified exact spectral basis. All deposited response numbers refer to finite waiting windows. The strict source-local obstruction uses the exact native integer blocks and does not depend on that spectral calculation.

## Finite mathematical statements

The Lean module [NativeOverlapStress.lean](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/Lean/ObserverPatchHolography/EinsteinBranch/NativeOverlapStress.lean) proves:

- conservation, the squared-distance decomposition, minimization and uniqueness of spectral pinching in a supplied spectral basis;
- the finite-window boundary-rate bound;
- propagation of ordinary and held-collar errors in the common-gain comparison;
- scalarity of the head-only commutant, and its zero response to sector-weight-preserving collar changes.

The native Hamiltonian-to-matrix-unit attachment is the exact rational check above. The finite-window integral identity and its numerical forward-error argument are analytic derivations. No theorem here supplies a local symmetric action stress, a proper-ball limit, ordinary G or an astronomical mass conversion.

## Reproduce

From the research repository root:

~~~sh
PYTHONPATH=code:. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -m matched_einstein_limit.native_overlap_stress.commutant
PYTHONPATH=code:. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -m matched_einstein_limit.native_overlap_stress.measure
PYTHONPATH=code:. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -m matched_einstein_limit.native_overlap_stress.source_certificate
~~~

These commands verify saved results. The explicit `--write` mode regenerates each receipt; the waiting-window regeneration diagonalizes the native 3840-dimensional sectors. Its caches are accepted only after residual and orthogonality checks against the actual generator. Source hashes bind the actual working-tree files. No upstream filing is authorized.
