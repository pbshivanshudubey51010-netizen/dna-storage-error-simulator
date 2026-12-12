# DNA Storage Error Simulator (Devanagari + Reed-Solomon)

## Problem
Errors happen when DNA is written and read. Without protection, even one small error can corrupt the whole message.

## What I built
A Python simulator that:
1. Converts Hindi text ("नमस्ते वाराणसी") into UTF-8 bytes.
2. Adds Reed-Solomon check bytes.
3. Converts the bytes into DNA letters (A, C, G, T).
4. Adds random letter-substitution errors to the DNA.
5. Decodes it and checks whether the full message came back correctly.

Each setting was run 300 times.

## Results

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

## What I learned
- Up to 2% error, RS(20) recovers the full message.
- At 5% error, going from 10 to 30 check bytes raised success from 25% to 98%.
- The cost is DNA length: 200 to 280 letters, about 40% longer.
- At 10% error, all three settings are weak.

## Limitations
- Errors are only letter substitutions. Deletions and insertions, which happen in real DNA, are not included.
- Error rates are assumed, not measured from real sequencing.
- The message is only 40 bytes. Results may differ for large archives.
- Random noise causes 1-3% variation between runs.

## Next steps
- Add deletion and insertion errors.
- Test long text split into blocks.
- Plot cost versus protection.

## How to run
Paste `simulator.py` into Google Colab and run it. No extra install is needed except `matplotlib`.
