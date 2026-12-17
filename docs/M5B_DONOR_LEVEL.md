# M5b: does the interferon response survive when donors, not cells, are the unit?

`python scripts/run_m5b.py --config configs/m5_enrichment.yaml` — 90 s, no network.

M5a ranked genes from a pooled comparison and ran GSEA on that ranking. Pooling treats the cells
of one donor as independent observations. They are not: this experiment has **8 donors measured
under both conditions**, so it has 8 independent units, not 24,000. The pooled test answers "do
interferon genes move in these cells"; only a donor-level test answers "do they move in these
people", which is the claim that generalises to a ninth donor.

## The expectation, and what actually happened

The open issue that scheduled this work predicted the pooled result would weaken. **It did not.**

| cell type | cells | donors | sets tested | donor-level calls | pooled GSEA calls | both | pooled only |
|---|---|---|---|---|---|---|---|
| B cells | 2,509 | 8 | 43 | 29 | 13 | 12 | 1 |
| CD14+ Monocytes | 5,204 | 8 | 47 | 40 | 19 | 18 | 1 |
| CD4 T cells | 10,325 | 8 | 46 | 29 | 13 | 13 | 0 |
| CD8 T cells | 1,986 | 8 | 42 | 22 | 13 | 13 | 0 |
| Dendritic cells | 344 | 6 | 40 | 35 | 14 | 14 | 0 |
| FCGR3A+ Monocytes | 1,534 | 8 | 42 | 33 | 18 | 17 | 1 |
| NK cells | 1,965 | 8 | 42 | 28 | 14 | 13 | 1 |

The donor-level test calls **more** sets than pooled GSEA, not fewer, and pooling found almost
nothing the donor-level test missed — `pooled only` is 0 or 1 everywhere. Whatever else is true,
the pooled analysis was not resting on cell-count inflation.

## The interferon response holds, decisively

Median paired difference in set score, stimulated minus control, across donors:

| cell type | IFN-α response | IFN-γ response |
|---|---|---|
| Dendritic cells | **3.88** | 2.82 |
| CD14+ Monocytes | 3.49 | 2.66 |
| B cells | 3.32 | 2.40 |
| CD8 T cells | 3.05 | 2.27 |
| CD4 T cells | 2.73 | 1.88 |
| NK cells | 2.69 | 2.06 |
| FCGR3A+ Monocytes | 2.65 | 2.07 |

Both sets move up in **every** cell type, with 6 to 8 of the 8 donors moving the same way in every
case. This is the one finding in the project that the design fully supports: it is a within-donor
paired comparison, every donor is its own control, and the effect is an order of magnitude larger
than anything else in the table.

The exact signed-rank test cannot resolve below 2/2⁸ = **0.0078** with 8 pairs, so that floor is
reported on every row rather than being discovered. Dendritic cells have 6 paired donors, where
the floor is 0.031.

## Why the extra calls are not extra findings

216 sets reach FDR < 0.25 across the seven cell types. Of those:

- **25** have a median difference ≥ 1.0
- **147** have a median difference below 0.5
- **109** move *down*

The scoring is relative — a set's score is its mean log2 CPM minus the mean over all tested genes
— so when a large, strong response raises part of the panel, it raises the background that every
other set is measured against, and they all pick up a small opposite shift. The shift is tiny but
extremely consistent across donors, and at n = 8 a consistent tiny shift is highly significant.

CD14+ monocytes shows it most clearly. Ranked by p-value, the top five are:

| term | median diff | FDR |
|---|---|---|
| COAGULATION | −0.53 | 5 × 10⁻⁸ |
| OXIDATIVE_PHOSPHORYLATION | −0.53 | 6 × 10⁻⁷ |
| EPITHELIAL_MESENCHYMAL_TRANSITION | −0.52 | 1 × 10⁻⁶ |
| KRAS_SIGNALING_DN | **+2.54** | 1 × 10⁻⁶ |
| DNA_REPAIR | −0.28 | 1 × 10⁻⁶ |

Four of the five cluster tightly around −0.5, which is the echo, not biology. The interferon sets
for this cell type sit at +3.49 and +2.66 — far larger, and further down the p-ranking.

**So the operative conclusion is about how to read the output, not about which pathways changed:**
rank by effect size, and treat the p-value as a filter rather than an ordering. A ranking by FDR
alone puts the compositional echo among the discoveries. This is a property of mean-centred set
scoring, not a defect in the test, and it is encoded as a test in `tests/test_donorlevel.py` so a
later change cannot quietly remove it.

## What this does and does not settle

- **Settles:** the interferon response is real at the level of people, not just cells, in all
  seven cell types. Pooling did not manufacture it.
- **Does not settle:** anything about the 147 small-effect calls. They are consistent with the
  echo and this analysis cannot separate a genuine small pathway shift from it. A set-score that
  centres on a stable housekeeping reference rather than the all-gene mean would be the way to try.
- **Does not settle:** whether the between-donor baseline differences M5a found in the control arm
  explain the null-split interferon calls. That analysis is `m5_donor_ifn_baseline.py` and is
  unchanged by this one.
- **Underpowered, stated rather than hidden:** dendritic cells have 6 paired donors and 344 cells.
  Its numbers are reported with the n = 6 floor beside them.
