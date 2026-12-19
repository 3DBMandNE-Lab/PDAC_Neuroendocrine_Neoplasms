# MYC-driven pancreatic neuroendocrine neoplasms: analysis code

Analysis code for the bulk and single-nucleus RNA-seq analyses of *Acinar-to-neuroendocrine metaplasia drives
MYC-induced pancreatic neuroendocrine neoplasms* (Vineetha et al.). The code computes the statistics and tables
reported in the paper; it contains no plotting code. The numbers behind each panel are in `source_data/` of the
data deposit.

## Layout

| Folder | Content |
|---|---|
| `1_snrna_preprocessing/` | 10x Flex library: probe reference, probe-barcode demultiplexing, STARsolo, library QC, SoupX, and `build_object.py` (QC, scVI, clustering, annotation) |
| `2_bulk_rnaseq/` | QC and normalisation, reference projection (NNLS), DESeq2, fgsea |
| `3_manuscript_analysis/` | Statistics reported in the paper, numbered in run order; `common.py` holds paths and sample definitions |
| `environment/` | Software versions and the Python environment |

## Data

The code reads the data deposit (Zenodo, DOI to be added). Download it and set `MC_PANNEN_DATA` to its folder, or
place it as `../Zenodo` next to this repository.

```
bash run_all.sh                 # bulk pipeline and manuscript analyses, about 5 min
SKIP_BULK=1 bash run_all.sh     # manuscript analyses only, about 3 min
```

Tables are written to `output/` (`MC_PANNEN_OUT`). `2_bulk_rnaseq` writes to `output/bulk_rnaseq`; the manuscript
analyses read the bulk tables from the deposit (`bulk_rnaseq/results`), which are the same files.
`1_snrna_preprocessing` starts from the FASTQ files (raw data accession to be added) and produces
`snRNA_annotated.h5ad`, which is in the deposit; scVI training is not bit-reproducible across machines, so the
deposited object is the reference for all downstream numbers.

## Samples

Single-nucleus RNA-seq, one animal per condition (statistics describe nuclei, not animals):

| Sample | Stage (histology) | Key in the data object |
|---|---|---|
| Control | wild type | `Control_CB1_F6` |
| MC7A5 II | preneoplastic | `MC_MC7A5_II` |
| MC6A5 | preneoplastic | `MC_tumour_MC6A5` |
| MC6A2 | tumour | `MC_MC6A2` |

The key `MC_tumour_MC6A5` is the name the library was given at sequencing and is not a stage.

Bulk RNA-seq: KC 6, KMC 6, MC 5 (SST+ MC_3, MC_4, MC_A9; SST− MC_5, MC_6), islet preparations 4 (S1–S4). Two
heterozygous MC tumours (HET) enter dispersion estimation only.

## Manuscript analyses

| Script | Analysis | Panels |
|---|---|---|
| `01_bulk_ne_markers_sst_subgroups.py` | Neuroendocrine markers in SST+ and SST− tumours | Fig 1D |
| `02_bulk_reference_projection_stats.py` | Projection weights by group, Mann–Whitney tests | Sup Fig 3D–F |
| `03_snrna_atlas_qc_composition.py` | QC summary, composition, marker detection | Fig 2D–G |
| `04_snrna_anm_ambient_test.py` | ANM nuclei against ambient-RNA nulls | Fig 3A–B, Sup Fig 3A–B |
| `05_snrna_beta_delta_identity.py` | β- and δ-cell genes against the ambient expectation | Sup Fig 4B |
| `06_bulk_ne_signature_gsea.R` | Neuroendocrine signature, fgsea | Sup Fig 5A |
| `07_bulk_ne_tf_expression.py` | Neuroendocrine and ductal transcription factors | Fig 6A |
| `08_snrna_anm_vs_control_acinar.py` | ANM nuclei vs control acinar nuclei: DE and GSEA | Fig 5E |
| `09_snrna_acinar_stage_gsea.py` | Acinar nuclei of preneoplastic and tumour pancreas vs control | Fig 5E |
| `10_signalling_gsea_summary.py` | Notch, Wnt, androgen sets in bulk tumours and acinar nuclei | Fig 5E |
| `11_snrna_cycling_identity.py` | Identity of cycling nuclei without cell-cycle genes | Sup Fig 2 |

Output file names carry the working figure numbers of the analysis (for example `Fig2_ANM_*`), which differ from
the panel numbers of the paper; the table above and `source_data/README.md` of the deposit give the mapping.
All random steps use fixed seeds.

## Software

| Software | Version |
|---|---|
| Python | 3.11.18 |
| scanpy | 1.11.5 |
| anndata | 0.12.19 |
| scvi-tools | 1.4.2 |
| torch | 2.14.1 |
| numpy | 2.4.6 |
| scipy | 1.17.1 |
| pandas | 2.3.3 |
| gseapy | 1.3.1 |
| statsmodels | 0.15.0 |
| leidenalg | 0.12.0 |
| umap-learn | 0.5.12 |
| scikit-learn | 1.9.1 |
| openpyxl | 3.1.5 |
| R | 4.4.0 |
| DESeq2 | 1.46.0 |
| edgeR | 4.4.2 |
| ashr | 2.2.63 |
| fgsea | 1.32.4 |
| msigdbr | 26.1.0 |
| SoupX | 1.6.2 |
| DropletUtils | 1.26.0 |
| data.table | 1.18.2.1 |
| STAR (STARsolo) | 2.7.11b |
| 10x probe set | Chromium Mouse Transcriptome Probe Set v1.0.1 (mm10-2020-A) |
| MSigDB | mouse 2024.1 (Hallmark, Reactome, GO BP) for single-nucleus analyses; msigdbr 26.1.0 for bulk |
