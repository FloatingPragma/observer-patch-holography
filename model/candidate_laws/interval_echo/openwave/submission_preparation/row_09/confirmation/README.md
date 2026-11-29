# Row 9 confirmation instrument

The runner implements the proposed short native echo on odd 320-owner prefixes, including both signed aperture boundaries. Its event bank joins the parent and far exchange records, aperture and complementary charge, independent external probe exit, and the clock and vacuum result. Local development cases use 23 and 45 dimers at $4n$ and $9n$. The held family consists of the ten odd prefixes from 25 through 43 at $7n$. Public registration and exact source binding are required before any held acquisition. [Task terms](../TASK_DRAFT.md) · [Local plan](../PREREG.json)

## Receiver and physical check

- The native aperture replaces one last-layer echo. Direct four-column comparisons verify both physical degree orders. The charge-zero continuation uses $K_0=(1+c)I/2+(c-1)i\gamma_a\gamma_b/2$, with the physical survival amplitude $c$. Its post-opening covariance remains pure. The explicit five-dimer orientation matrices check the joined absorption-and-vacuum comparison on both boundaries.
- On either signed branch the incoming double or vacancy fixes the inner aperture dimer. All the untouched tail dimers still use their native exchange and phase rotates. The full local signed-tail matrix is checked against the reduced one- or two-dimer clock. Its independently prepared signed standard is read at its own spectral line on the same instrument. The whole-guide vacuum record on this stock keeps the charged branches and their clock hits as vacuum refusals.
- The separately routed material pointers are checked against direct whole-guide stock differences. The signed external source acts before and after opening, and its conditioned fringe preserves the later phase and vacuum law. The two independently specified meter dwells retain both output ports and both quadratures. A contrast-zero meter control keeps the pulse and signs while changing the charged fringe.
- The parent clock uses independent two-quadrature counts and dyadic phase unwrapping. The ordinary mode energy includes every physical wait in the compact calendar, with a bounded spectral residual. A matched half-duty control retains a resolved native neighbor handoff and both signed references, with the calibrated mode above the light window.
- The source phase prepares an exact parent exchange eigenword. An initial read records that signed level without changing the preparation. Both final parent signs, far signs, and their separate omissions are kept. The local parity comparison, complete vacuum test and amplitude budget bound the contribution of one incoming light mode for each record. The far intervention has its own induced-mode bound and separate high-sign verdict.

The observer tape labels the three terminal outcomes as clock and vacuum, clock and nonvacuum, or clock refusal. The vacuum bit is the read of the complete calibrated exchange word. Individual nonvacuum patterns are grouped under their rejection outcome. The finite full-support source checks and planted reference modes are separate from the event bank. [Instrument](instrument.py) · [Count reconstruction](records.py)

## Reproduce development cases

Run from the workspace root with the author checkout's NumPy and SciPy environment. Pass another matching checkout to `--rer`.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
oph_python=reverse-engineering-reality/.venv/bin/python
oph_runner=openwave/row_09/confirmation/run.py
"$oph_python" -B -W error "$oph_runner" inventory
"$oph_python" -B -W error "$oph_runner" development --hold 4 --output /tmp/row09-development-4.json
"$oph_python" -B -W error "$oph_runner" verify /tmp/row09-development-4.json
"$oph_python" -B -W error "$oph_runner" development --hold 9 --output /tmp/row09-development-9.json
"$oph_python" -B -W error "$oph_runner" verify /tmp/row09-development-9.json
"$oph_python" -B -W error "$oph_runner" sensitivity --output /tmp/row09-sensitivity.json
~~~

`inventory` uses addresses, degrees and the native wiring route alone. All ten proposed prefixes give an address-only enrollment at both mouths, with 25 first. `development` accepts only the exposed lengths and holds. `verify` checks saved counts and their probability bounds without source evolution. Moving the accepted counts from the vacuum to the nonvacuum exit and leaving the denominator intact produced a verification refusal. Each optional output destination is created once. The development and held streams use disjoint seeds. Each future held event bank uses $2^{32}$ simulated original launches, separate clock and event seeds 98236 and 98237, and simultaneous 99% intervals on the registered comparisons. Counts are draws from the computed finite law. Both are in the receipt. The sampling grid and signed floating-point residual are explicit. [Code digests](bindings.json) · [Signed development counts, complete tape digests and outcomes](development.json)

The minimum across both mouths of the 99% lower parent-source excess passes at all four exposed appointments. The 45-dimer higher far outcome at $9n$ misses its own bound. Conditioning on both far outcomes together still clears the bound there. No exposed lower-parent contrast can be inferred from the matching data that omit both exchange readings.

| Dimers | Hold | Joint light excess lower bound per start | Higher far after its bound |
| ---: | ---: | ---: | ---: |
| 23 | $4n$ | 0.0015765855 | 0.0000078442 |
| 23 | $9n$ | 0.0016665042 | 0.0001007528 |
| 45 | $4n$ | 0.0004032996 | 0.0000017160 |
| 45 | $9n$ | 0.0004011461 | −0.0000105855 |

The `sensitivity` runner compares the original cold bath and a native product of independently prepared $X=+$ dimers. It compares the antecedent clock label with a complete Fourier read retaining every positive diagonal label below the isolated parent's threshold. The four timing registers give orthogonal outcomes $(j,j,j,j)$ for distinct $j$. All other labels form the complement. Both stocks at 23 dimers clear the joint lower-parent comparison with both clocks. At 45 dimers both stocks clear it at the antecedent label and fail the spectral impurity bound with the full positive clock grid. The guard, actual material links and ordinary pulse schedule still have separate A6 ancestry. [Matched alternatives](sensitivity.py) · [Development outcomes](development.json)

## Future public acquisition

Run `bindings` with the exact nominated author checkout to print the code manifest. The public author preregistration carries `confirmation.schema = 1`, `confirmation.code_bindings`, `confirmation.official_task_path` and `confirmation.official_task_sha256` beside the existing plan and term digests. The allocated OpenWave task names the plan and source binding. The public author registration can follow the task commit without embedding its own commit hash in its contents.

After that public registration, pass the immutable author and task commits and exact task path to `confirm`. The runner reads the registered public files, checks the local author Git objects for all bound RER dependencies, checks every local term and source digest, and only then evaluates held prefixes. Each geometry, calibration refusal and scientific contrast has a receipt. A failed registered primary gate returns exit 1. Missing or mismatched registration returns exit 2. The held scientific banks in this packet have no recorded acquisition. [Runner](run.py) · [Gate checklist](../CHECKLIST.md)
