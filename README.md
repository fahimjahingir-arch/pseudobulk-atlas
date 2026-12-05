# pseudobulk-atlas

Multi-donor PBMC single-cell RNA-seq, analysed the way a careful reviewer would want: cell QC
checked against genotype ground truth, a batch-integration benchmark, and differential expression
that respects the donor as the unit of replication (pseudobulk) instead of treating cells as
independent samples.

> Research/education project. Not for clinical use.

**Status:** M1 (load, QC, doublets, embedding) and M2 (integration benchmark) done. Annotation,
pseudobulk DE and pathway analysis are next (see Roadmap).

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

## Layout
```
configs/        YAML configs (one per milestone)
scripts/        pipeline entry points (run_m1.py, run_m2.py)
src/pbatlas/    io (GEO download + loader), qc, preprocess, integrate, metrics, config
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
```
macOS/Linux:
```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt && .venv/bin/pip install -e .
.venv/bin/python -m pytest
LOCALAPPDATA="$HOME/.local/share" .venv/bin/python scripts/run_m1.py --config configs/m1_qc.yaml
LOCALAPPDATA="$HOME/.local/share" .venv/bin/python scripts/run_m2.py --config configs/m2_integration.yaml
```
Install the CPU build of torch before `requirements.txt`
(`pip install torch==2.15.0 --index-url https://download.pytorch.org/whl/cpu`).
M1 takes about 90 s and M2 about 5.5 min on a laptop CPU (download aside).
`run_m2.py --subsample 2000` gives a 1-minute smoke test.

## Roadmap
- [x] **M1** load, QC (MAD), Scrublet benchmarked against demuxlet, HVG/PCA/UMAP/Leiden
- [x] **M2** integration benchmark: none vs Harmony vs BBKNN vs scVI with scIB-style metrics
- [ ] **M3** annotation: markers vs CellTypist; confusion and unassigned fraction
- [ ] **M4** per-cell Wilcoxon vs pseudobulk DESeq2; donor-permutation null for false positives
- [ ] **M5** pathway enrichment, REPORT.md

## License
MIT. See `LICENSE`.
