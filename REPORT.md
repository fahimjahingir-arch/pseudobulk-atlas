# What does a single-cell differential expression result actually support?

Fahim Jahingir · December 2026 · [`fahimjahingir-arch/pseudobulk-atlas`](https://github.com/fahimjahingir-arch/pseudobulk-atlas)

## Abstract

A standard single-cell workflow — QC, integration, annotation, differential expression, pathway
enrichment — was run end to end on Kang et al. 2018, in which 8 lupus donors were each measured
with and without 6 h of IFN-β. At every stage the question asked was not "what does the pipeline
output" but "what would this output look like if there were nothing to find".

The answer at the differential-expression stage is stark. Under a null where the two groups differ
in nothing, a cell-level Wilcoxon test returns a **median of 162 significant genes** and up to 559;
donor-level pseudobulk with DESeq2 returns **zero, on every single split**. The two methods agree
closely on effect direction when there *is* an effect — Spearman 0.97 on log2 fold change — so the
difference is not what they measure, it is what they treat as an independent observation.

The interferon response itself survives the strictest test available here: a paired donor-level
comparison across all 7 cell types, with 6 to 8 of 8 donors moving the same way in every one.

## 1. The dataset, and why it suits the question

Kang et al. 2018 ([GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583), batch 2)
pooled 8 donors into one 10x lane per condition, then assigned every droplet to a donor by
genotype using demuxlet. That gives something rare: **8 biological replicates measured under both
conditions**, with donor identity known per cell rather than inferred.

24,119 cells survive QC over 15,617 genes. Two data problems were found and are worth recording
because both are silent:

- **313 stimulated cells carry a `-11` barcode suffix** in the GEO metadata where the count matrix
  has `-1`. Before this was fixed they were dropped without a message. The loader now repairs them
  only when the match is unambiguous.
- **The released matrices contain zero mitochondrial counts** — 13 MT genes present, 0.0 total
  counts, no cell with any. The usual mito-fraction QC filter therefore does nothing on this
  dataset. The pipeline reports that rather than reporting a filter that passed.

## 2. Integration: the metric and the biology disagree

Four approaches were compared on the cleaned cells: none, Harmony, BBKNN and scVI. By standard
scIB-style scoring Harmony wins, 0.836 against 0.628 for no integration.

**That score is close to meaningless here.** Each 10x lane is also one condition, so batch and
biological effect are perfectly confounded, and a method rewarded for mixing batches is rewarded
for erasing the thing the study is about. Measured directly: after Harmony, a smoothed interferon
score separates stimulated from control cells at AUROC **0.742**. After scVI it is 0.966, after
BBKNN 0.983.

Harmony did not integrate this dataset well. It scored well on a metric that cannot distinguish
integration from deletion. No downstream analysis in this project uses integrated coordinates.

## 3. Annotation: accuracy hides what is lost

| method | accuracy | macro-F1 |
|---|---|---|
| marker genes, per cell | 0.680 | 0.614 |
| CellTypist, per cell | 0.590 | 0.566 |
| marker genes, cluster vote | **0.866** | 0.600 |
| CellTypist, cluster vote | 0.781 | **0.652** |

Cluster voting lifts marker accuracy to 0.866 and leaves macro-F1 flat, because it recovers **0%
of CD8 T cells** — they are absorbed into the NK and CD4 clusters. Accuracy cannot see a cell type
disappearing; macro-F1 can. In one CD14+ monocyte cluster a 13% minority label won the vote, so
72% of those cells were relabelled as the other monocyte type: voting propagates a confident error
as readily as it corrects a noisy one.

CellTypist is confidently wrong in a specific way — it calls most CD14+ monocytes "intermediate
macrophages", getting 0.5% of stimulated ones right, while its median confidence on them *rises*
after stimulation, from 0.46 to 0.85.

## 4. The main result: what a cell-level test supports

Two tests were run on the same cells: a per-cell Wilcoxon rank-sum test, and pseudobulk —
summing counts per donor and condition, then DESeq2 on the 16 resulting samples.

On the real comparison they broadly agree. Wilcoxon calls 11,086 genes significant across the
seven cell types, pseudobulk 7,387 of the same 25,424 tested, and their log2 fold changes correlate
at Spearman **0.97**. If the question is "which genes moved", either answers it.

Then the same tests were run on nulls — relabelled splits where, by construction, there is no
condition difference to find:

| null design | method | median false discoveries | max | splits with ≥ 1 |
|---|---|---|---|---|
| within donor | Wilcoxon | **162** | 559 | 100% |
| within donor | pseudobulk DESeq2 | **0** | 0 | **0%** |
| between donor | Wilcoxon | 81 | 130 | 100% |
| between donor | pseudobulk DESeq2 | 0 | 7 | 31% |

Under a within-donor null — splitting one donor's cells at random, where any difference is noise —
the cell-level test returns a median of 162 significant genes and never returns none.
Donor-level pseudobulk returns zero every time.

This is the whole argument of the project in one table. The two methods measure the same biology;
they disagree about what counts as a replicate. 24,000 cells from 8 people are 8 independent
observations, and a test that treats them as 24,000 will find structure in noise.

The between-donor null is the more interesting half: pseudobulk is not perfectly clean there
(31% of splits call something, up to 7 genes), because real differences between these donors exist.
That led to a follow-up showing the control arms differ in baseline interferon state, which is
expected in lupus and is a property of the cohort, not a bug in the test.

## 5. Does the finding survive the strictest test?

M5a ran GSEA on the pooled ranking, which inherits the same problem. M5b repeated it with donors as
the unit: for each cell type and gene set, score each donor-condition pseudobulk, take the paired
within-donor difference, and test across donors.

**The interferon response holds everywhere.** Median paired difference in IFN-α response score,
stimulated minus control: 3.88 in dendritic cells, 3.49 in CD14+ monocytes, down to 2.65 in
FCGR3A+ monocytes — up in all 7 cell types, with 6 to 8 of 8 donors moving the same way in each.
The exact signed-rank test cannot resolve below 2/2⁸ = 0.0078 at this n, and that floor is
reported on every row.

The donor-level test also called **more** sets than pooled GSEA, not fewer, and pooling found
almost nothing it missed. The prediction that motivated this milestone was wrong, and the reason
is instructive: with an effect this large and this consistent, 8 paired donors is ample.

But 216 sets reach FDR < 0.25, and only 25 have a median difference above 1.0 while 147 sit below
0.5 and 109 point *downward*. The set score is relative — mean log2 CPM of the set minus the mean
over all tested genes — so a strong response in part of the panel lifts the background every other
set is measured against, and they all acquire a small opposite shift that is tiny, highly
consistent, and therefore highly significant. In CD14+ monocytes the four most significant terms
by p-value cluster at about −0.5 and are this echo; the interferon sets sit at +3.49 and +2.66.
**Rank by effect size; use the p-value as a filter, not an ordering.**

## 6. What this is not

- **Not a new method.** Pseudobulk for single-cell DE is established practice. What is here is the
  measurement of what ignoring it costs, on a dataset where the right answer is checkable.
- **Not a general false-discovery rate.** 162 is this dataset, these cell types, this test. The
  direction of the effect generalises; the number does not.
- **Not an annotation benchmark.** Author labels are treated as ground truth and were themselves
  produced by a marker-based workflow.
- **Not resolved on the small pathway calls.** The 147 small-effect sets are consistent with the
  compositional echo and this analysis cannot separate them from genuine small shifts. A score
  centred on a stable reference rather than the all-gene mean is the way to try.
- **Not using the integrated embeddings.** They are reported and then not relied on, for the reason
  in section 2.

## 7. What would change the conclusion

| finding | what would overturn it |
|---|---|
| cell-level nulls are inflated | a null design where Wilcoxon is calibrated and pseudobulk is not |
| interferon response is donor-level real | a cohort where the paired direction is inconsistent across donors |
| Harmony erased the signal | evidence the interferon score is a poor proxy for the response |
| voting loses CD8 T cells | a graph where CD8 cells form their own cluster at usable resolution |

## 8. Reproducing this

```bash
python scripts/run_m1.py --config configs/m1_qc.yaml            # QC, doublets, embedding
python scripts/run_m2.py --config configs/m2_integration.yaml   # integration benchmark
python scripts/run_m3.py --config configs/m3_annotation.yaml    # annotation
python scripts/run_m4.py --config configs/m4_de.yaml            # DE and the nulls
python scripts/run_m5.py --config configs/m5_enrichment.yaml    # pooled enrichment
python scripts/run_m5b.py --config configs/m5_enrichment.yaml   # donor-level, 90 s
pytest -q                                                       # 66 tests, no data needed
```

The cached AnnData (77 MB) and the MSigDB gene sets are not committed; M1 rebuilds the former from
GEO with a checksum. CI runs the test suite on every push and needs neither.

## Data

- Kang HM, Subramaniam M, Targ S, et al. *Nat Biotechnol* **36**, 89–94 (2018).
  [doi:10.1038/nbt.4042](https://doi.org/10.1038/nbt.4042) — GEO
  [GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583), batch 2.
- MSigDB Hallmark v2024.1.Hs; Reactome pathways, downloaded 2026-12-08.
