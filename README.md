# pseudobulk-atlas

Multi-donor PBMC single-cell RNA-seq, analysed the way a careful reviewer would want: cell QC
checked against genotype ground truth, a batch-integration benchmark, and differential expression
that respects the donor as the unit of replication (pseudobulk) instead of treating cells as
independent samples.

> Research/education project. Not for clinical use.

**Status:** M1 (load, QC, doublets, embedding) done. Integration benchmark, annotation,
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

## Layout
```
configs/        YAML configs (one per milestone)
scripts/        pipeline entry points (run_m1.py)
src/pbatlas/    io (GEO download + loader), qc, preprocess, config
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
```
macOS/Linux:
```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt && .venv/bin/pip install -e .
.venv/bin/python -m pytest
LOCALAPPDATA="$HOME/.local/share" .venv/bin/python scripts/run_m1.py --config configs/m1_qc.yaml
```
M1 takes about 90 s on a laptop CPU (download aside).

## Roadmap
- [x] **M1** load, QC (MAD), Scrublet benchmarked against demuxlet, HVG/PCA/UMAP/Leiden
- [ ] **M2** integration benchmark: none vs Harmony vs BBKNN vs scVI with scIB-style metrics
- [ ] **M3** annotation: markers vs CellTypist; confusion and unassigned fraction
- [ ] **M4** per-cell Wilcoxon vs pseudobulk DESeq2; donor-permutation null for false positives
- [ ] **M5** pathway enrichment, REPORT.md

## License
MIT. See `LICENSE`.
