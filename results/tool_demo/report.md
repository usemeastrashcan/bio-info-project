# Leakage-free split report

- Input: `/home/uber/Documents/bio-info-proj/data/processed/deeploc.fasta` (17786 proteins, 11114 clusters at >= 30% identity / 80% coverage)
- Train: 14174  Test: 3612 (requested fraction 0.2, achieved 0.2031)

| class | train | test | test fraction |
|---|---|---|---|
| Cell membrane | 2177 | 589 | 0.213 |
| Cytoplasm | 3650 | 921 | 0.202 |
| Extracellular | 2339 | 597 | 0.203 |
| Mitochondrion | 1642 | 413 | 0.201 |
| Nucleus | 4366 | 1092 | 0.200 |

## Verification (MMseqs2 easy-search test vs train, -s 7.5)

- Highest best-hit identity of any test protein: **1.000**
- Mean / median best-hit identity: 0.399 / 0.356
- Test proteins with no hit at all: 58
- Fraction of test proteins with best identity > 30% / 50% / 90%: 0.682 / 0.184 / 0.010
- Highest identity among hits covering >= 80% of the test protein: 1.000

Note: clustering is a heuristic. Hits above the threshold can remain, usually over short
regions (low coverage). The numbers above are reported as found, not hidden.
