# Ginsenoside Rg3 targets the pre-invasive to invasive transition of lung adenocarcinoma

Companion code and intermediate result tables for the manuscript:

> Predicted targets of ginsenoside Rg3 in the pre-invasive to invasive transition of lung
> adenocarcinoma: an integrative analysis of bulk and single-nucleus transcriptomes with
> network pharmacology.

## Data (all public; none redistributed here except small derived tables)

| Dataset | Use | Access |
|---|---|---|
| GSE102511 | Bulk RNA-seq, 17 donors x 3 stages (normal / AAH / LUAD) | downloaded automatically by `R/01_load_qc.R` |
| GSE308103 | snRNA-seq validation (normal / AAH / AIS / MIA / LUAD) | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE308nnn/GSE308103/suppl/GSE308103_RAW.tar` (1.5 GB) |
| GSE282617 | Second independent bulk RNA-seq validation cohort (normal / AIS / MIA / IAC) | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE282nnn/GSE282617/suppl/GSE282617_processed_data.csv.gz` |
| RCSB PDB | Docking receptors: CA4=3FW3, MAOB=2V5Z, IDH1=1T0L, STAT3=6NJS, KDR=4AG8 | `https://files.rcsb.org/download/<id>.pdb` |
| SwissTargetPrediction | Rg3 (PubChem CID 9918693) predicted targets | `rg3_targets_swisstarget.csv` (included, repo root) |
| STRING v12 | protein-protein interaction edges, score >= 400 | `PPI_string_edges.tsv` (included, repo root) / re-downloaded by `R/04_figures.R` |
| KEGG REST API | pathway definitions | `rest.kegg.jp`, cached by `python/01_kegg_enrichment.py` |

## Order of execution

```
export RG3_ROOT=/path/to/this/repo

# 1. Bulk RNA-seq: QC, paired limma DE, WGCNA, figures
Rscript R/01_load_qc.R
Rscript R/02_limma_two_windows.R      # -> DEG_onset_*.csv, DEG_progression_*.csv
Rscript R/03_wgcna.R                  # -> WGCNA_*.csv
Rscript R/04_figures.R                # -> Fig2A-D; computes the 22 bridge genes

# 2. KEGG over-representation (one-sided hypergeometric, dataset-restricted background)
python3 python/01_kegg_enrichment.py  # -> KEGG_targets93_bgDEG.csv, KEGG_bridge22_bgDEG.csv

# 3. Single-nucleus validation (GSE308103)
#    download GSE308103_RAW.tar into $RG3_ROOT/sn/, then: tar xf GSE308103_RAW.tar -C sn/extracted
python3 python/02_pseudobulk.py        # per-sample pseudobulk, 999 target genes only (speed)
python3 python/03_validate_direction.py  # direction concordance; Spearman rho
python3 python/10_recompute_rho.py     # full-transcriptome library-size rho (sample level)
python3 python/11_patient_delta_rho.py   # within-patient paired deltas (n=8) + mixed model
Rscript R/05_fig3_snRNA.R              # -> Fig3_snRNA_validation.png

# 4. Cell-type localisation (22,425-nucleus subsample; full series exceeded available memory)
python3 python/04_build_subsample.py   # -> sn_counts_sub.npz (300 nuclei/sample, fixed stride)
python3 python/05_cluster_annotate.py  # Leiden clustering + marker-score cell-type calls

# 5. Supplementary Table S2
python3 python/06_make_table_S2.py

# 6. Second independent bulk cohort (GSE282617) — direction concordance of the 22 bridge genes
#    download GSE282617_processed_data.csv.gz into $RG3_ROOT/third_dataset/
python3 python/07_validate_third_cohort.py   # onset 14/16, progression 7/11; Spearman rho 0.57 / 0.37

# 7. Molecular docking (Rg3 vs CA4/MAOB/IDH1/STAT3/KDR), exhaustiveness 32, 20-Å grid
#    deps: AutoDock Vina 1.2.5, Open Babel 3.1.1; PDB files downloaded by the script
cd docking && python3 08_molecular_docking.py   # -> docking_results.csv
python3 09_grid_sensitivity_kdr.py              # KDR ±2-Å grid-centre sensitivity
```

## Reference outputs

`results/` contains the exact tables used in the manuscript (DEG lists, bridge genes, WGCNA module–stage
correlations, PPI degree, KEGG enrichment, single-nucleus composition and bridge-gene expression by
cell type and stage). Re-running the pipeline should reproduce them; KEGG output was verified to be
identical when re-run from this repository.

## Environment

- R 4.3.2+ with limma 3.58.1, WGCNA 1.72.5, ggplot2, igraph, ggrepel, data.table
- Python 3.12 with scanpy 1.12.4, anndata, leidenalg, python-igraph, umap-learn, pandas, numpy, scipy, matplotlib, openpyxl
- AutoDock Vina 1.2.5 and Open Babel 3.1.1 for molecular docking
- STRING and KEGG were accessed 27 November 2026; pathway/interaction content may change on re-query

## Notes on analysis choices

- Differential expression uses a donor-paired design (`~0 + stage + donor`); group contrasts are
  built with `makeContrasts()`. Passing a coefficient name directly to `topTable()` on a cell-means
  design returns absolute expression, not a group difference — this is a common limma pitfall.
- WGCNA runs single-threaded (`disableWGCNAThreads()`); on a memory-constrained machine,
  `maxBlockSize` was capped at 5000 and soft-threshold selection used only the 5000 most variable
  genes to avoid out-of-memory kills.
- Gene symbols in the public GSE102511 matrix include spreadsheet-mangled entries
  (e.g. `MARCH1` stored as `"1-Mar"`); these are repaired in `R/03_wgcna.R`.
- KEGG enrichment uses an explicit background (KEGG-annotated genes intersected with the genes
  retained after QC, not all KEGG genes) and a one-sided hypergeometric test, matching the rest of
  the manuscript's statistical convention (over-representation tests are one-sided; unless
  otherwise stated, other tests are two-sided).
- The single-nucleus cell-type analysis is a 22,425-nucleus subsample (up to 300 nuclei per sample,
  fixed stride), not the full 798,025-nucleus series, for the same memory reason as WGCNA.
  Cluster proportions should be read as estimates, not exact counts.
- Docking is exploratory: the 20-Å grid is centred on the co-crystallised ligand of each receptor,
  exhaustiveness is 32, and Rg3 carries 27 rotatable bonds. CA4/MAOB/IDH1 were prepared without
  their catalytic cofactors and a ±2-Å grid-centre sensitivity test shows the VEGFR2 prediction is
  the least robust; docking scores are predicted affinities, consistent with but not proof of
  physical binding. The STAT3 native-ligand re-docking control failed (RMSD 3.39 Å).

## License

Code: MIT. Data tables derive entirely from public sources (GEO, STRING, KEGG, SwissTargetPrediction)
and are redistributed here only as the small derived summaries needed to reproduce the figures.
