# Equal marked returns at the positive probe, different work prices

**Observer 33360896 sends its question at receipt count 0. On both guides, its 62nd incoming payment brings back the positive source’s reply mark.** On independent copies of those same openings, paying detector 32676891’s task costs one extra unit on the straight guide and zero on the exchanged guide. The source, probe, their measured signs, the responding station and the final payer of the reply are the same. This is one observer comparison for OW-20. [Marked endpoint records](marked-readings.json) · [Independent work assay](../README.md)

## 2a · What the two instruments measure

The probe and source are distinct stations in a bounded Level 202 installation. Before release, the laboratory sets the guides and receiver priority. Two copies of each quiet opening separate the work instrument from the signal instrument. In the work experiment, source 32676884 and probe 33360896 each receive one unit. The 85-reporter assay independently reads each as positive. Each launch order produces ten paid contacts. The meter attempts one payment to 32676884 and counts how many extra units it needs. The archive includes both paid legs and the closing task. [Work tickets](books.json.gz) · [Source and probe preparations](../PLAN.md)

On the signal copy the laboratory clears the other message marks, puts one native bit at the caller, a different bit at the reflector, and funds **only the caller**. The law forwards the union of message bits on every ordinary payment. No receiver is forced to answer and no payment is directed by the signal reader. The caller dates its first issue carrying the question and its first incoming payment carrying both bits. Only the reflector initially owns the second bit. Its very first journal entry receives the question at credit 1. Its next entry issues both bits, still at credit 1. The caller can recognize the answer from its own notebook.

| Caller | Receiving priority | First joint return, straight | First joint return, exchanged |
| --- | --- | ---: | ---: |
| Probe 33360896 | Standard | 62 | 62 |
| Probe 33360896 | Alternate | 64 | 63 |
| Source 32676884 | Standard | 61 | 53 |
| Source 32676884 | Alternate | 60 | 54 |

In the first row, even the caller’s journal entry number (182) and last payer (32674305) coincide. Its first issue uses different doors on the two guides. Clearing the reflector’s mark eliminates the recognizable reply in all 32 funded controls while preserving every local direction and payment order at the nine stations. With no pulse, all 32 marked and unmarked openings stay quiet. Two pulse sizes (384 and 768 units) and two boundary collars (five and nine contacts) reproduce every endpoint reading in the table. These are deterministic checks on this preparation. [Complete marked books](marked-books.json.gz) · [Independent reader](read_marks.py)

## 2b · What the relays can agree on

The nine observers can also identify an outward and return path by comparing their paid tickets. The laboratory fixes one eight-contact roster across both guides. At each relay select the first outgoing payment on the next door after the specified incoming one, matching both ends by ordinal and message. After the first outward launch, the prompt return along that roster reaches the probe at **92** receipt credits on both guides at standard priority. All 16 ticket ordinals and all 15 local waits agree. The source waits two of its own receipt credits to send on this particular return door. Ordinary propagation already delivered the marked answer at credit 62. The endpoint mark can travel by any paid route. [Bilateral tickets and all local waits](readings.json)

At the same priority, selecting the reflector’s second eligible return makes the pooled reading 101 versus 100. Using the middle station as reflector gives 31 versus 32 prompt credits. The reverse-direction prompt reading along the full roster is 62 versus 62, while the alternate priority gives the probe 94 versus 93. The books cover the first 24 issues on the enrolled door, both reply ordinals, both reflectors, callers, priorities, collars and positive pulse sizes (3,072 matched paths). In 472 of 768 prompt matched-rank comparisons the two elapsed counts agree. All 24 starts on the standard forward full path coalesce onto one terminal ticket per guide. These ranks are correlated readings from the same notebook. The silent marking convention nominates no return; physical silence is tested separately by withholding the pulse. [Registered path comparison](PLAN.md) · [Reader](read.py)

**What this decides.** A forecast using only the two positive signs and the probe’s first marked round-trip count must output one price for both guides. Since the measured prices are 0 and 1, at least one error is at least half a work unit. The same bound holds if that forecast also uses the forward roster count and all its local waits. The guide still changes which source the scientific probe causes to pay. A comparison at several independently calibrated separations, with this source–probe coupling controlled, remains open. Each date here counts that observer’s receipts. Relating the counts to elapsed modular time, a signal speed and a common distance requires additional calibration.

Run `python3 -IBS read.py` and `python3 -IBS read_marks.py` in this folder to verify the two archives and the work assay. With NumPy and the native service compiler available, `python3 -IB acquire.py` and `python3 -IB marked.py` independently reproduce the data. [Acquisition](acquire.py) · [Native message controls](marked.py)

Reversing the measured sign at the same probe preserves its marked return and downstream work on the straight guide. Pricing the closing stocks and reading the 85 reporters locates the difference at the launch station. [Fixed-probe test](fixed_probe/README.md)
