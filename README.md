# pseudobulk-atlas

Multi-donor PBMC single-cell RNA-seq, analysed the way a careful reviewer would want: cell QC
checked against genotype ground truth, a batch-integration benchmark, and differential expression
that respects the donor as the unit of replication (pseudobulk) instead of treating cells as
independent samples.

> Research/education project. Not for clinical use.

**Status: complete.** M1 (load, QC, doublets, embedding), M2 (integration benchmark), M3
(annotation), M4 (per-cell vs pseudobulk DE with donor nulls), M5 (pathway enrichment) and M5b
(donor-level paired test) are done. Full write-up: [`REPORT.md`](REPORT.md).

**The result in one table.** On nulls where the two groups differ in nothing by construction:

| null design | method | median false discoveries | max | splits with ≥ 1 |
|---|---|---|---|---|
| within donor | cell-level Wilcoxon | **162** | 559 | 100% |
| within donor | pseudobulk DESeq2 | **0** | 0 | **0%** |
| between donor | cell-level Wilcoxon | 81 | 130 | 100% |
| between donor | pseudobulk DESeq2 | 0 | 7 | 31% |

The two tests agree at Spearman 0.97 on log2 fold change when there *is* an effect. They disagree
about what counts as a replicate: 24,119 cells from 8 donors are 8 independent observations.

The interferon response survives the strictest available test — a paired donor-level comparison
across all 7 cell types, 6 to 8 of 8 donors moving the same way in each
([`docs/M5B_DONOR_LEVEL.md`](docs/M5B_DONOR_LEVEL.md)).

## Data
Kang HM *et al.* Multiplexed droplet single-cell RNA-sequencing using natural genetic variation.
*Nat Biotechnol* 36, 89–94 (2018). [doi:10.1038/nbt.4042](https://doi.org/10.1038/nbt.4042).
GEO [GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583), batch 2: PBMCs from
**8 lupus patients**, pooled and run on one 10x lane per condition: **control vs IFN-β (6 h)**.
That gives 8 donors per condition, paired. Donor identity and doublet status come from
**demuxlet** (from SNPs, not expression), which gives an independent ground truth for doublet
detection. GEO data are public. Raw files are downloaded by the pipeline and never committed.

## M1 results (from `results/m1/m1_summary.json`)
| | |
|---|---|
| Annotated droplets loaded | 29,065 (14,619 ctrl / 14,446 stim), 35,635 genes |
| Low-quality cells (per-sample 5-MAD on UMIs/genes, ≥200 genes) | 397 |
| Cells after QC + doublet removal | 24,119 cells × 15,617 genes |
| Scrublet vs demuxlet doublets, AUROC (all / ctrl / stim) | 0.860 / 0.872 / 0.846 |
| Scrublet AUPRC (prevalence 0.114) | 0.535 |
| Scrublet auto-threshold calls in the **stim** lane | **0** (recall 0.0) |
| Fixed 10%-per-lane operating point: precision / recall | 0.609 / 0.518 |
| Leiden vs author labels, ARI / NMI | 0.500 / 0.661 |
| Cells in clusters ≥95% one condition | 97.3% |

Findings so far:
1. **Scrublet ranks doublets well in both lanes, but its automatic threshold fails in one.** In the
   IFN-β lane the simulated-doublet score histogram was not bimodal enough for the automatic
   threshold, so Scrublet called no doublets at all, while AUROC there was still 0.846. Calling a
   fixed expected fraction per lane recovers recall of 0.49 in that lane. Lesson: check the threshold
   per batch, not just the score.
2. **Demuxlet is not a complete ground truth.** It sees only doublets between two *different*
   donors. With these donor proportions, about 15% of doublets are expected to be same-donor
   (Σpᵢ² = 0.157 ctrl, 0.150 stim). Some Scrublet "false positives" are probably real doublets.
3. **Doublet detection depends on cell type.** Fixed-rate recall is 0.70 for CD8 T doublets but
   0.37 for CD4 T and 0.08 for megakaryocyte doublets
   (`results/m1/scrublet_recall_by_celltype.csv`). Doublets of two similar cells are hard to see.
4. **A "too many UMIs" QC rule is not a doublet filter.** The high-count MAD rule catches 1.9% of
   demuxlet doublets.
5. **The released matrices contain no mitochondrial counts** (13 MT- genes, 0 UMIs), so mito-%
   QC is uninformative here. The pipeline reports this (`mito.informative = false`) rather than
   pretending a mito threshold did something.
6. **Data repair:** 313 stimulated cells in the GEO metadata carry a `-11` barcode suffix where the
   matrix has `-1`. The loader repairs these only when the mapping is unambiguous (unit-tested).
7. **Without integration, condition dominates the graph.** 97.3% of cells fall in Leiden clusters
   that are ≥95% one condition, so each cell type splits into a ctrl and a stim cluster
   (ARI 0.50). This motivates M2.

![QC](results/m1/qc_violins.png)
![Doublets](results/m1/doublet_benchmark.png)
![UMAP](results/m1/umap_overview.png)

## M2 results: integration benchmark (from `results/m2/`)
Four ways to build the cell graph on the 24,119 QC-passed cells, all with the 10x lane as the
batch: **none** (PCA kNN), **Harmony** (harmonypy 0.2), **BBKNN** (re-implemented, 8 neighbours
per lane) and **scVI** (10-d latent, 60 CPU epochs, ~3 min). Every method is scored on its kNN
graph (16 neighbours) with scIB-style metrics (Luecken *et al.* 2022, *Nat Methods*); ASW needs an
embedding, so BBKNN has none.

| method | batch ASW | iLISI | graph conn. | cell-type ASW | NMI | ARI | batch score | bio score | scIB overall | ISG AUROC after graph smoothing |
|---|---|---|---|---|---|---|---|---|---|---|
| none | 0.722 | 0.000 | 0.913 | 0.570 | 0.660 | 0.500 | 0.545 | 0.682 | 0.628 | 0.995 |
| Harmony | 0.945 | 0.793 | 0.920 | 0.597 | 0.794 | 0.822 | 0.886 | 0.803 | **0.836** | **0.742** |
| BBKNN | n/a | 0.115 | 0.941 | n/a | 0.757 | 0.799 | 0.528 | 0.852 | 0.722 | 0.983 |
| scVI | 0.868 | 0.053 | 0.962 | 0.585 | 0.790 | 0.816 | 0.628 | 0.798 | 0.730 | 0.966 |

**The catch: in this dataset the lane *is* the biology.** Each condition was run on its own lane,
so "batch" and "IFN-β stimulation" are the same variable. A high batch-removal score means the
method erased the stimulation response. Standard scIB scoring would crown Harmony, which here is
the method that destroys the most signal. The last column measures this directly: a canonical
interferon-stimulated-gene (ISG) score separates stim from ctrl cells almost perfectly
(AUROC 0.995 within each cell type). After averaging the score over each cell's graph neighbours,
which is what clustering, smoothing and imputation effectively do, Harmony's graph has pulled it down
to 0.742, while BBKNN (0.983) and scVI (0.966) keep it.

Findings:
1. **All three methods fix the global problem.** Without integration 97.3% of cells sit in clusters
   that are ≥95% one condition. With any method, the NMI-best Leiden clusters follow cell type
   (ARI 0.80–0.82 vs author labels, up from 0.50) and barely track condition (NMI with condition
   0.000 Harmony, 0.123 BBKNN, 0.000 scVI, vs 0.420 unintegrated).
2. **They differ locally.** Harmony mixes conditions inside every cell type (median scaled iLISI
   0.79). scVI and BBKNN align cell types across lanes but keep stim and ctrl cells as separate
   neighbourhoods within each type (iLISI 0.05 and 0.12). The UMAP grid shows this: scVI and BBKNN
   put the two conditions side by side inside one cell-type island.
3. **Global and local metrics disagree.** scVI's clusters ignore condition, yet its neighbourhoods
   don't mix. Reporting only cluster-level scores (NMI/ARI) or only neighbour-level scores
   (iLISI) would give opposite conclusions about scVI.
4. **Mixing depends on cell type.** Harmony mixes CD14+ monocytes least (iLISI 0.60, vs 0.82–0.86
   for T, B and NK cells), consistent with monocytes having the strongest IFN-β response
   (`results/m2/ilisi_by_celltype.csv`).
5. **Practical choice for this project:** cell-type annotation (M3) can use an integrated graph to
   match cell types across conditions. Differential expression (M4) must use the **uncorrected
   counts** with condition in the model. No corrected embedding is used for DE.

Caveats: cLISI saturates at 1.000 for every method (median 8-class LISI ≈ 1), so it does not
discriminate here. The NMI-optimal Leiden resolution was 0.2, the lowest value in the grid, for
all three integrated graphs. LISI uses row-normalized connectivities, not scIB's
perplexity-calibrated weights. scVI was trained for a fixed 60 epochs: the train ELBO is still
falling slowly (`results/m2/scvi_elbo.png`). One seed only.

![Trade-off](results/m2/tradeoff.png)
![UMAP grid](results/m2/umap_grid.png)

## M3 results: cell-type annotation (from `results/m3/`)
Two annotators, each mapped into the authors' 8 labels:
- **Markers:** `score_genes` on 3–4 canonical genes per type (no interferon-stimulated genes),
  argmax, `unassigned` if the best score is ≤ 0 or within 0.1 of the runner-up.
- **CellTypist** `Immune_All_Low` (98 labels): a fixed, pre-specified label map; labels outside
  PBMC types become `other`.

Each runs per cell and with cluster majority voting over over-clustered Leiden (resolution 2.0) on
the unintegrated, Harmony and scVI graphs from M2. The reference is the authors' cluster labels,
which are a reference, not ground truth.

| method | accuracy | macro-F1 | unassigned/other | ctrl acc | stim acc |
|---|---|---|---|---|---|
| marker, per cell | 0.680 | 0.614 | 0.123 | 0.712 | 0.650 |
| CellTypist, per cell | 0.590 | 0.566 | 0.199 | 0.599 | 0.581 |
| marker, vote on Harmony | 0.866 | 0.600 | 0 | 0.868 | 0.863 |
| CellTypist, vote on Harmony | 0.781 | 0.652 | 0 | 0.791 | 0.771 |
| CellTypist, vote on unintegrated | 0.829 | 0.686 | 0 | 0.931 | 0.730 |
| *CellTypist lenient map (post hoc), vote on Harmony* | *0.927* | *0.772* | *0* | *0.936* | *0.918* |

Findings:
1. **CellTypist is confidently wrong on monocytes, and more so under IFN-β.** It labels most CD14+
   monocytes "Intermediate macrophages" (51% ctrl, 70% stim), so per-cell CD14+ recall is 0.22 in
   ctrl and 0.005 in stim. Its median confidence on those cells *rises* from 0.46 to 0.85 under
   stimulation. The probability measures how well a cell fits the model's training data, not
   whether the label is right, and it does not flag this shift.
2. **Voting raises accuracy but erases rare types.** Marker voting on Harmony reaches 0.866
   accuracy while recovering **0% of CD8 T cells** (absorbed into NK and CD4 T clusters) and 1% of
   dendritic cells. Accuracy rises 0.19, but macro-F1 falls 0.014. Report per-type recall, not just
   accuracy (`results/m3/recall_by_type_all_methods.csv`).
3. **Voting can amplify a minority error.** Because voting ignores `other`, CD14+ clusters vote for
   the leftover minority label ("Non-classical monocytes", 13% per cell). After voting, 72% of
   CD14+ monocytes are labelled FCGR3A+.
4. **Stimulation hurts both annotators in specific types.** Marker recall drops from 0.89 to 0.63
   for CD14+ monocytes and from 0.84 to 0.61 for B cells. CellTypist's B-cell confidence falls
   from 0.70 to 0.41, and 19% of stimulated B cells are called regulatory T cells.
5. **The graph matters for voting.** On the unintegrated graph, ctrl and stim cells sit in separate
   clusters, so CellTypist voting there scores 0.931 in ctrl but 0.730 in stim. On Harmony the gap
   shrinks to 0.791 vs 0.771.
6. **The two annotators disagree a lot per cell** (Cohen's κ 0.41). Voting on Harmony raises
   agreement to κ 0.65.
7. **Each annotator has blind spots.** The marker sets miss dendritic cells (FCER1A/CLEC10A/CD1C
   are sparse at this depth; recall 0.13). CellTypist misses megakaryocytes (recall 0.12, mostly
   called T cells). The marker sets were fixed before the run and not tuned against the
   reference, which would overfit it.

The lenient row adds three macrophage labels to the monocyte mapping *after* seeing finding 1. It
shows that most of CellTypist's error is label-vocabulary mismatch, but it is a post-hoc choice
and is reported separately for that reason.

![Confusion](results/m3/confusion_matrices.png)
![Recall by condition](results/m3/recall_by_type_condition.png)

## M4 results: per-cell Wilcoxon vs pseudobulk DESeq2 (from `results/m4/`)
Stim vs ctrl within each author cell type. **Per-cell:** scanpy Wilcoxon rank-sum on
log-normalised values, with every cell treated as a replicate. **Pseudobulk:** raw UMIs summed
per donor x condition (samples with < 10 cells dropped), then pydeseq2 with a paired design
`~ donor + condition`. Both tests use the same genes (>= 10 reads in >= 3 pseudobulk samples).
Megakaryocytes are skipped because only 4 donors have >= 10 cells in both arms. Runtime is about
23 min on 7 CPU workers, almost all of it the null runs.

**Real IFN-beta contrast** (genes at FDR < 0.05, `real_summary.csv`):

| cell type | cells | donors | Wilcoxon | pseudobulk | both | Wilcoxon only | Spearman log2FC |
|---|---|---|---|---|---|---|---|
| CD14+ Monocytes | 5204 | 8 | 3823 | 2850 | 2650 | 1173 | 0.99 |
| CD4 T cells | 10325 | 8 | 2242 | 1341 | 1317 | 925 | 0.97 |
| FCGR3A+ Monocytes | 1534 | 8 | 1789 | 1248 | 1224 | 565 | 0.98 |
| B cells | 2509 | 8 | 1165 | 728 | 723 | 442 | 0.97 |
| NK cells | 1965 | 8 | 787 | 508 | 500 | 287 | 0.97 |
| Dendritic cells | 344 | 6 | 728 | 426 | 419 | 309 | 0.97 |
| CD8 T cells | 1986 | 8 | 552 | 286 | 283 | 269 | 0.93 |

The two methods agree on fold-change direction and size (Spearman 0.93–0.99), and nearly every
pseudobulk hit is also a Wilcoxon hit. Wilcoxon calls 34–93% more genes. The null experiments
below show what those extra calls are worth.

**Donor-level nulls** (`null_summary.csv`). Every balanced split of the donors into two halves
is run: 35 splits for 8 donors and 10 for the 6 eligible DC donors.
- *Between-donor:* ctrl cells only, donors split 4 vs 4 into mock groups A and B (`~ mock`).
  There is no treatment, so every call is a false discovery driven by donor differences.
- *Within-donor:* stim/ctrl labels swapped for half the donors, keeping the pairing
  (`~ donor + contrast`). The real effect cancels across donors in the paired analysis.
  For the pooled per-cell test it cancels only if donors contribute equal cell numbers, so
  part of the Wilcoxon signal here is leaked real effect. Treat the between-donor null as the
  clean one.

| null | cell type | Wilcoxon median FD (max) | pseudobulk median FD (max) | Wilcoxon raw p < 0.05 | pseudobulk raw p < 0.05 |
|---|---|---|---|---|---|
| between-donor | CD14+ Monocytes | 303 (725) | 0 (19) | 19.5% | 2.8% |
| between-donor | CD4 T cells | 265 (683) | 0 (40) | 14.7% | 2.1% |
| between-donor | FCGR3A+ Monocytes | 81 (169) | 0 (7) | 15.2% | 2.7% |
| between-donor | CD8 T cells | 84 (130) | 0 (15) | 15.0% | 1.7% |
| between-donor | NK cells | 22 (117) | 0 (3) | 11.6% | 1.9% |
| between-donor | B cells | 16 (61) | 0 (5) | 9.3% | 1.7% |
| between-donor | Dendritic cells | 1.5 (13) | 1 (3) | 9.4% | 2.1% |
| within-donor | CD14+ Monocytes | 642 (1790) | 0 (1) | 23.9% | 0.3% |
| within-donor | CD4 T cells | 162 (1202) | 0 (0) | 12.9% | 0.9% |

(FD = genes at FDR < 0.05 in a split where none should be. The raw-p columns are the mean
fraction of genes with p < 0.05; a calibrated test gives 5%.)

Findings:
- **Pseudoreplication inflates false positives by two orders of magnitude.** With donors as the
  only difference between groups, the per-cell test reports a median of 265–303 "DE" genes in
  CD4 T cells and CD14+ monocytes, and at least one false discovery in 100% of splits for six of
  seven cell types. Its raw p-values fall below 0.05 for 9–20% of genes instead of 5%. The QQ
  plots show null p-values as small as 1e-100.
- **More cells make it worse, not better.** Per-cell p-values shrink with the number of cells,
  while the donor effect they are measuring does not. Inflation broadly tracks cell number
  (DCs, 157 ctrl cells: median 1.5; CD14+ monocytes and CD4 T, 2,600–5,100: median 265–303),
  but donor heterogeneity matters too (CD8 T > B cells despite fewer cells). The number of
  donors, not cells, sets the real sample size.
- **Pseudobulk DESeq2 is calibrated to slightly conservative.** Its median is 0 false
  discoveries everywhere, with 1.7–2.8% of raw p < 0.05 under the between-donor null. Under the
  within-donor null it is very conservative (0.3–0.9%), because the half of donors with flipped
  labels turns the real response into extra dispersion.
- **Not perfect:** in 46% of between-donor CD4 T splits, pseudobulk still calls at least one
  gene (max 40). A 4 vs 4 donor comparison has little information for estimating dispersion,
  and some splits happen to line up with real donor structure. Per-gene null results were not
  saved, so which genes recur has not been checked yet.
- **Consequence for the real contrast:** in CD14+ monocytes the between-donor null alone gives
  the per-cell test a median of 303 (max 725) calls, so a large share of the 1,173
  Wilcoxon-only genes cannot be told apart from donor variation. They are not evidence of extra
  IFN-beta biology.

![Real contrast](results/m4/real_n_sig.png)
![Null false discoveries](results/m4/null_false_discoveries.png)
![Null QQ](results/m4/null_qq.png)

## M5 results: pathway enrichment on both rankings (from `results/m5/`)
GSEA preranked (gseapy 1.3.2, 1,000 gene-set permutations, sets of 15–500 tested genes, seed 0)
within each cell type, on two rankings of the same genes: the **pseudobulk** pydeseq2 Wald
statistic and the **per-cell** Wilcoxon z-score. Gene sets: MSigDB Hallmark v2024.1 (50 sets) and
Reactome (2,874 sets, 787–878 testable per cell type), both CC BY 4.0. The files are downloaded
once and their sha256 is logged in `run_meta.json`. The M4 between-donor null (ctrl cells only, 35
donor splits per cell type, 10 for DCs) is then run through the full chain:
DE → ranking → Hallmark GSEA.

**Real IFN-β contrast** (`real_summary.csv`, `real_agreement.csv`):

| cell type | Hallmark FDR < 0.05, pseudobulk / Wilcoxon | IFN-α NES, pseudobulk / Wilcoxon | Reactome FDR < 0.05: both / Wilcoxon only / pseudobulk only | Reactome NES Spearman |
|---|---|---|---|---|
| CD14+ Monocytes | 16 / 17 | 2.84 / 3.03 | 62 / 43 / 20 | 0.81 |
| CD4 T cells | 9 / 9 | 2.78 / 2.62 | 27 / 54 / 19 | 0.95 |
| FCGR3A+ Monocytes | 11 / 12 | 2.72 / 2.88 | 61 / 21 / 11 | 0.93 |
| B cells | 7 / 8 | 2.64 / 2.57 | 54 / 18 / 2 | 0.96 |
| NK cells | 9 / 8 | 2.68 / 2.65 | 53 / 6 / 6 | 0.93 |
| CD8 T cells | 8 / 8 | 2.69 / 2.55 | 52 / 8 / 4 | 0.94 |
| Dendritic cells | 4 / 3 | 2.57 / 2.98 | 58 / 11 / 1 | 0.92 |

1. **Both rankings recover the expected biology.** In every cell type, Hallmark IFN-α and IFN-γ
   response are the top two sets under both rankings (NES 2.46–3.12, FDR < 0.001). Reactome
   "Interferon alpha/beta signaling" leads the pseudobulk ranking in CD4 T cells and CD14+
   monocytes. At the Hallmark level the two rankings agree closely (NES Spearman 0.94–0.98).
2. **The per-cell ranking adds a translation signature that pseudobulk does not support.** In CD4
   T cells, 54 Reactome sets reach FDR < 0.05 only under the Wilcoxon ranking. Almost all are
   ribosome/translation sets (peptide chain elongation, NMD, 40S pool, rRNA processing), with
   NES ≈ −2.8 for Wilcoxon and −1.3 to −1.9 (FDR 0.08–0.46) for pseudobulk. Some broader sets
   ("Translation", "Signaling by ROBO receptors") flip sign. The same ribosomal genes (RPS27,
   RPS26, RPL13, RPS18, …) are called by Wilcoxon in 89–100% of the CD4 T *null* splits
   (`null_gene_recurrence_wilcoxon_top50.csv`). Very highly expressed genes give the per-cell
   test the most power, so small donor-level shifts in them reach the top of its ranking.
   Pathways built from them then inherit that artefact.

**Pathway-level donor null** (`null_summary.csv`, `null_term_recurrence.csv`). No treatment, so
every set called is a false positive *for the stim-vs-ctrl question*:

| cell type | DE genes, median: pseudobulk / Wilcoxon | Hallmark sets FDR < 0.05, median (max): pseudobulk / Wilcoxon | splits with ≥ 1 set: pseudobulk / Wilcoxon |
|---|---|---|---|
| CD14+ Monocytes | 0 / 303 | 6 (17) / 5 (13) | 100% / 97% |
| CD4 T cells | 0 / 265 | 3 (11) / 4 (11) | 91% / 97% |
| FCGR3A+ Monocytes | 0 / 81 | 2 (13) / 3 (9) | 83% / 71% |
| B cells | 0 / 16 | 2 (11) / 2 (9) | 80% / 97% |
| NK cells | 0 / 22 | 1 (3) / 1 (6) | 51% / 71% |
| CD8 T cells | 0 / 84 | 0 (4) / 1 (4) | 37% / 54% |
| Dendritic cells | 1 / 1.5 | 1 (4) / 1.5 (5) | 90% / 70% |

3. **Pseudobulk fixes gene-level inflation but not pathway-level inflation.** With the pseudobulk
   ranking the median number of DE genes under the null is 0 everywhere, yet a median of 0–6
   Hallmark sets still pass GSEA FDR < 0.05. In CD14+ monocytes the null calls as many sets as
   the real contrast does (max 17 vs 16 real). The GSEA FDR here is not calibrated for a
   between-donor comparison, whichever ranking feeds it.
4. **Why: these donors differ in baseline interferon state.** For each donor's *control*
   pseudobulk I computed an IFN-α Hallmark score: mean log2 CPM of the set genes minus the mean
   over all genes (`donor_ifn_baseline.csv`). It spans 0.8–1.7 log2 units across the 8 lupus
   donors, 29–51% of the median IFN-β effect, and the same donors sit at the extremes in most
   cell types (1015/1016 high, 107 low). Across null splits, the IFN-α NES tracks how unevenly
   a split divides baseline IFN state: Spearman 0.68–0.93 for the pseudobulk ranking, 0.56–0.87
   for Wilcoxon (`null_ifn_vs_donor_baseline.csv`). IFN-α is called in 69% of CD14+ monocyte
   null splits. So the enrichment is real biology, donor-level interferon heterogeneity (common
   in lupus), but it has nothing to do with the treatment.
5. **The fault is in the null hypothesis, not the ranking.** Preranked GSEA permutes *genes*. It
   asks whether a set is more extreme than random genes in this ranking (a *competitive* test).
   It does not ask whether the difference would reappear with different donors. Coordinated
   gene programmes that vary between donors (interferon, TNF/NF-κB, which recur in up to 63% of
   splits) pass the competitive test easily. The pseudobulk ranking tracks the donor gap
   *more* faithfully because it measures donor-level differences correctly. A pathway result
   about a condition needs a null that resamples the unit of replication: permute condition
   labels across donors (phenotype permutation), or use a self-contained donor-level test on
   set scores, or use a correlation-adjusted competitive test (CAMERA).
6. **What pseudobulk still calls under the null is interpretable.** In 35 CD4 T splits, the
   genes pseudobulk calls more than once include immediate-early and stress genes (NR4A2, ZFP36,
   RGS1, RGS2, 2 splits each), the ISG IFI44L (3) and AES (4, the most frequent)
   (`null_gene_recurrence_pseudobulk.csv`).
   In B cells, HBA1/HBA2/HBB are called in 5 of 35 splits, which points to red-cell
   contamination in one donor's sample. Sex-linked genes (XIST, RPS4Y1, DDX3Y) do not appear in
   any pseudobulk null call.

Caveats: NES saturates (≈ 2.5–3) and is not an effect size: real IFN-α NES is only modestly
above the null NES of the same set (median |NES| 2.4 when called under the CD14+ null). One
seed, 1,000 permutations, so FDR values of 0 mean < 1/1,000. Reactome sets overlap heavily, so
the 54 Wilcoxon-only CD4 T sets are a handful of correlated ribosome programmes, not 54
independent findings. The real-contrast stage took about 35 min (25–65 s per cell type, but
30 min for CD4 T cells, cause not investigated); the null stage took 17 min on 7 workers.

![Hallmark NES](results/m5/hallmark_nes_heatmap.png)
![Reactome agreement](results/m5/reactome_nes_scatter.png)
![Pathway null](results/m5/null_pathway_calls.png)

## Layout
```
configs/        YAML configs (one per milestone)
scripts/        pipeline entry points (run_m1.py ... run_m5.py, m5_donor_ifn_baseline.py)
src/pbatlas/    io (GEO download + loader), qc, preprocess, integrate, metrics, annotate,
                pseudobulk, de, enrich, config
tests/          pytest unit tests on synthetic data (no download needed)
results/        metrics (JSON/CSV) and figures produced by the scripts
```
Large files live outside the repo: raw data in `%LOCALAPPDATA%/GITHERO/data/pseudobulk-atlas`,
processed `.h5ad` in `%LOCALAPPDATA%/GITHERO/cache/pseudobulk-atlas` (paths are set in the config).

## Reproduce
Windows (PowerShell):
```powershell
py -3 -m venv .venv
.venv\Scripts\pip install -r requirements.txt
.venv\Scripts\pip install -e .
.venv\Scripts\python -m pytest
.venv\Scripts\python scripts\run_m1.py --config configs\m1_qc.yaml
.venv\Scripts\python scripts\run_m2.py --config configs\m2_integration.yaml
.venv\Scripts\python scripts\run_m3.py --config configs\m3_annotation.yaml
.venv\Scripts\python scripts\run_m4.py --config configs\m4_de.yaml
.venv\Scripts\python scripts\run_m5.py --config configs\m5_enrichment.yaml
.venv\Scripts\python scripts\m5_donor_ifn_baseline.py --config configs\m5_enrichment.yaml
```
macOS/Linux:
```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt && .venv/bin/pip install -e .
.venv/bin/python -m pytest
LOCALAPPDATA="$HOME/.local/share" .venv/bin/python scripts/run_m1.py --config configs/m1_qc.yaml
LOCALAPPDATA="$HOME/.local/share" .venv/bin/python scripts/run_m2.py --config configs/m2_integration.yaml
LOCALAPPDATA="$HOME/.local/share" .venv/bin/python scripts/run_m3.py --config configs/m3_annotation.yaml
LOCALAPPDATA="$HOME/.local/share" .venv/bin/python scripts/run_m4.py --config configs/m4_de.yaml
LOCALAPPDATA="$HOME/.local/share" .venv/bin/python scripts/run_m5.py --config configs/m5_enrichment.yaml
LOCALAPPDATA="$HOME/.local/share" .venv/bin/python scripts/m5_donor_ifn_baseline.py --config configs/m5_enrichment.yaml
```
Install the CPU build of torch before `requirements.txt`
(`pip install torch==2.15.0 --index-url https://download.pytorch.org/whl/cpu`).
M1 takes about 90 s, M2 about 5.5 min, M3 about 1 min, M4 about 23 min and M5 about 50 min (7 workers) on a laptop CPU (downloads aside;
M3 needs M2's cached embeddings and fetches the CellTypist model once).
`run_m2.py --subsample 2000` gives a 1-minute smoke test. `run_m5.py --null-only` reuses the saved
real-contrast results and reruns only the donor null.

## Roadmap
- [x] **M1** load, QC (MAD), Scrublet benchmarked against demuxlet, HVG/PCA/UMAP/Leiden
- [x] **M2** integration benchmark: none vs Harmony vs BBKNN vs scVI with scIB-style metrics
- [x] **M3** annotation: markers vs CellTypist, per cell and cluster-voted; confusion, per-type recall, confidence under stimulation
- [x] **M4** per-cell Wilcoxon vs pseudobulk DESeq2; between- and within-donor permutation nulls for false positives
- [x] **M5a** GSEA preranked (Hallmark, Reactome) on both rankings; pathway-level donor null; baseline-IFN check
- [x] **M5b** donor-level paired pathway test, REPORT.md, CI

## License
MIT. See `LICENSE`.
