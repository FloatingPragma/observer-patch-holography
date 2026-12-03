# How many different messages can the receiver actually distinguish?

The horizon entropy route in the OPH cosmology paper requires a physical encoder, a receiver and a specified domain of permitted continuations. We tested a simpler question directly. Can a named observer recover information chosen by preparers on reachable seams, even if the total initial load is the same in every experiment? [Physical capacity premise](../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L155)

On five disjoint, mutually enrolled seams, each pair of preparers selected (0,2), (1,1) or (2,0). The selection of stations used the baseline enrolled contacts and receiver coverage before inspecting any encoded value. We kept their order, enrollment, other preparations and detector randomness fixed. The five pairs always carried ten loads. There are 243 possible messages. The receiver decodes one trit from the addressed readings of each pair. A reader retaining only the five pair sums gives the identical record (2,2,2,2,2) on all messages.

On the complete 80- and 320-observer spheres we reran material repair, bookings and the native asynchronous scheduler through every observer's seal for each message. Observer 13 recovered all 243 messages on each sphere. Across the complete histories of all observers, every intended change preserved the reachable origins, journal versions and ingress slots. On Level 202 we checked the central receiver's first eight versions against both endpoint readings on the mutually enrolled links. We then replayed the five-pair encoding on that bounded versioned relay. It decoded all 243 messages. That latter experiment tests the counterfactual relay on certified inputs. The released slice itself contains a single preparation. [Receipts and decoded counts](prepared-messages.json)

| Complete sphere | Origins in observer 13's sealed journal | Disjoint reachable seams selected | Guaranteed capacity of this alphabet | Whole-screen quarter area if the pixel calibration is applied |
|---|---:|---:|---:|---:|
| Level 1 | 80 | 36 | 39.55 nats | 32.62 nats |
| Level 2 | 317 | 142 | 156.00 nats | 130.48 nats |

The capacity bound for this particular preparer/reader follows exactly. Enrollment depends on the registered votes independently of the initial load choice. Each station's first shared sharp reading preserves its chosen preparation, and the journal propagates that origin and value unchanged. On any selected disjoint list of k such pairs, distinct input words therefore yield distinct records at the receiver. All 3ᵏ choices conserve the sum of the encoded loads. Three additional full-length preparations on each small sphere checked this inference across every selected seam. The listed seam counts are a constructive lower bound obtained by greedy matching.

If the entire simulator preparation alphabet were identified with the quarter-area writable capacity of those small screens, its measured interface and finite continuation rule would already permit too many messages. The load preparer is an experimental input control. A physical horizon entropy claim needs the repertoire of messages **physically writable and jointly readable at that horizon**, under its physical constraints. Fixed initial load sum supplies no independent equality of energy, backreaction or proper area. The Level 202 prefix certifies delivery for the named local preparations and does not measure the capacity of the whole cosmological screen.

From the RER root with Python 3.11+, NumPy, SymPy and a C++17 compiler, run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.prepared_messages LEVEL202_MATERIAL --verify
~~~

Use `--tables FILE` to supply an existing registered response table. Otherwise the replay builds it from the pinned source. [Replay source](prepared_messages.py)
