# DNA Storage Error Simulator (Devanagari + Reed-Solomon)

A small simulator that shows how much Reed-Solomon error correction helps when Hindi text is stored in DNA letters.

## Problem
Errors can happen when DNA is written and read. Without protection, even one wrong letter can corrupt the stored message.

## What I built
A Python simulator that:
1. Converts Hindi text ("नमस्ते वाराणसी") into UTF-8 bytes. This text is 40 bytes, because each Devanagari character takes 3 bytes.
2. Adds Reed-Solomon check bytes. RS(10) means 10 check bytes, which can fix up to 5 damaged bytes. RS(20) fixes up to 10, and RS(30) fixes up to 15.
3. Converts the bytes into DNA letters (A, C, G, T), 4 letters per byte.
4. Adds random errors: substitutions first, then insertions and deletions.
5. Decodes the DNA and checks the result.

A run counts as a success only if the decoded text matches the original exactly. Each setting was run 300 times.

## Results: substitution errors

Percentage of runs where the full message was recovered:

| Error | RS(10), 200 letters | RS(20), 240 letters | RS(30), 280 letters |
|---|---|---|---|
| 0% | 100% | 100% | 100% |
| 0.5% | 100% | 100% | 100% |
| 1% | 99% | 100% | 100% |
| 2% | 92% | 100% | 100% |
| 5% | 25% | 78% | 98% |
| 10% | 0% | 4% | 15% |

![Graph](graph.png)

Later independent runs gave results within 5 percentage points of this table.

## Results: insertions and deletions

Reed-Solomon alone cannot handle lost or extra letters, because every letter after the change shifts position. Even at a 0.5% insertion+deletion rate, success dropped to roughly 40-46%, and at 5% it was 0%.

| Indel rate | RS(10) | RS(20) | RS(30) |
|---|---|---|---|
| 0% | 100% | 100% | 100% |
| 0.5% | 46% | 38% | 42% |
| 1% | 17% | 19% | 21% |
| 2% | 5% | 4% | 4% |
| 5% | 0% | 0% | 0% |

![Indel graph](graph_indel.png)

Adding more check bytes barely helped here, unlike with substitutions. Real DNA storage systems avoid this by splitting data into short indexed pieces.

## What I learned
- Up to 2% substitution error, RS(20) recovered the full message in all 300 runs. This is an observed result, not a guarantee.
- At 5% substitution error, going from 10 to 30 check bytes raised success from 25% to 98%.
- The cost is DNA length: 200 to 280 letters, about 40% longer.
- At 10% substitution error, all three settings are weak.
- Insertions and deletions are much more damaging than substitutions, and more check bytes do not fix them.

## Limitations
- Each selected letter is replaced by a random choice from A, C, G, T, so about 1 in 4 replacements keeps the same letter. The effective substitution rate is about 75% of the listed rate.
- Insertions and deletions are decoded without any index or alignment method, so this shows the weakness of plain Reed-Solomon, not of a full DNA storage design.
- Error rates are assumed, not measured from real sequencing.
- Only one short message was tested. Results may differ for large archives.
- Random noise causes 1-5% variation between runs.

## Next steps
- Split the message into short indexed pieces so one insertion or deletion damages only one piece.
- Test long text split into blocks.
- Plot cost versus protection.

## How to run
Paste `simulator.py` into Google Colab and run it. No extra install is needed except `matplotlib`. It prints the results and saves `graph.png` and `graph_indel.png`.
