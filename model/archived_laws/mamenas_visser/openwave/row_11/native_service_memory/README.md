# A held daughter’s orbital tag needs a service record

The first observer recorded a daughter’s three-valued orbital tag at port 0
after a signed one-mark delivery. A receiver then applied 256 forward native
services that left the material mark at port 0. With the sequence of chosen
seams withheld, independently calibrated detector probabilities could differ by
at most **0.373796 percentage points** between any pair of original tags, for
every measurement on the receiving assembly described here. The two fixed
receivers measured gaps of at most **0.364520 percentage points**. Parked,
repeated single-seam and retained-sequence controls separated all three tags
by at least **99.999740 percentage points**. All bounds include simultaneous
99% counting and calibration uncertainty. [Protocol](DESIGN.md) ·
[Raw count banks and retained words](records.json.gz)

Both observer banks were replayed on each of levels 12 and 13 for each neutral
helicity herald. The 240 source excerpts were independently re-extracted and
matched against the mounted formation directory on My Passport. The upstream
records keep every parent and face refusal. All 5,204,220,670 admitted simulated
continuations kept one mark at the actual far port and recorded zero additional
impulse. The smallest arm-and-label bank had 11,249,585 admissions. The five
candidate services are the registered incident seams at the same public
contrast \(\sqrt2\). Each forward service preserves location and sector. Its
blank partner is a fresh independent maximally mixed state within the
unmarked triplet. Each such partner has the same output for every chosen
seam. [Held USB excerpt](../held_daughter_order/sources.json.gz) ·
[Signed terminal calibration](../terminal_impulse_daughter/README.md) ·
[Registered seam service](../../../candidate.py)

## From calibration to the possible detector records

Two stations used independent Cartesian and phase-superposition preparation
and readout standards in different frames. They measured all 225 yes/no
cells for a block of 64 independently chosen seams. The means are
independent of the held tag banks. The eight trace-zero Hermitian directions
form an orthonormal frame, so the real \(8\times8\) response matrix from those
cells measures the block's response on differences of marked-port
preparations. Adding a Frobenius bound on the propagated binomial intervals
gave an upper bound \(\eta=0.238529\) on the block norm. The executable retains
each station's measured matrix norm and uncertainty contribution. The hidden
bank evaluates the exact finite mixture over all schedule words before drawing
its counts. The retained-word arm instead logs eight explicitly booked words
per station and uses the individually transported reference frame.
[Measurement and replay](measure.py)

All the hypothesis differences here are between orthogonal marked-port tag
projections \(P_i,P_j\), with Hilbert–Schmidt distance \(\sqrt2\) and zero
trace. The unchanged blank partners, terminal location and impulses can be
absorbed into the receiver's effective three-dimensional detector effect
\(E\) with \(0\leq E\leq I\). Its trace part contributes equally to both
hypotheses. The centered effect has squared norm at most \(2/3\), by applying
the three-eigenvalue bound to \(E\). Four independent blocks contract the
tag difference by at most \(\eta^4\). The finite detector bound therefore
puts the gap in any receiver event at most \(2\eta^4/\sqrt3\). With equally
enrolled tags, compare all three device decisions to the probabilities on
one reference tag. At most two gaps enter the sum, so even the best
three-label receiver can recover the tag correctly at most **33.582530%**
of the time on the stated assembly. When the receiver gets the exact word,
unitary conjugation transports both the preparation and its readout by
the same ordered product, preserving their shared reading.
[Checked finite detector and decision bounds](NativeServiceMemory.lean)

The calibration and finite implication establish quantitative loss of access
to an upstream orbital record under this native service protocol, while
material charge and location stay fixed. The three calibrated labels survive
when the relevant frame history is available. Physical charged-species
identification still requires a preparation and record with independently
identified family coupling or other identifying response. The quantified
receiver has access to the delivered mark, controlled blank partners,
location and terminal impulse. An external record of the service word or
additional physical degrees of freedom can change the conclusion. The
present comparison uses simulated observer counts on the held USB inputs.

## Replay

From the repository root run the count reconstruction. The optional excerpt
check reads the mounted disk and verifies the original extracted bytes.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_11.native_service_memory.measure

OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_11.held_daughter_order.extract \
  "/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129"
~~~

From the Lean directory run the finite proof check.

~~~sh
lake env lean -j1 \
  ../model/candidate_laws/mamenas_visser/openwave/row_11/native_service_memory/NativeServiceMemory.lean
~~~
