# Dual RNA-seq of Chardonnay grapevine and Erysiphe necator

This repository holds the code for a dual RNA-seq study of grape powdery mildew.
The host is *Vitis vinifera* cv. Chardonnay. The pathogen is *Erysiphe necator*.

## Experimental design

- Two pathogen isolates: EnFRAME01 and BPPQ.5. 
- Eight time points: 2, 4, 8, 12, 24, 48, 72 and 96 hours post inoculation (hpi).
- Three biological replicates for each isolate and time point.
- Mock-inoculated or water leaves are the control for the host.

## Workflow

### Genome annotation (done once, before alignment)

```
  Pinot Noir genome + GFF        Chardonnay haplotype-1 genome
             |                               |
             +---------------+---------------+
                             |
  HPC/0_Lifroff_pinot_chalad.sh   Liftoff: move the Pinot Noir gene
                                  models onto the Chardonnay genome
                             |
             Chardonnay GFF/GTF for STAR and featureCounts
```


```
                 Raw paired-end FASTQ files
                            |
  HPC/1_checking_md5_raw_files.sh     MD5 check of the raw files
  HPC/1.1_running_fastQC_raw.sh       FastQC on the raw reads
  HPC/2_fastp_trimming.sh             fastp trimming, then FastQC again
                            |
                     Clean read pairs
                            |
  HPC/sequential/Vi_chardonay_scripts/
     1_vi_idx.sh                      STAR index, Chardonnay
     vi_run.sb  (or 2_vi_aln.sh)      STAR: all reads -> Chardonnay
                            |
            +---------------+----------------+
            |                                |
     Host BAM files                   Reads that did not map
            |                         to Chardonnay
            |                                |
            |     HPC/sequential/EnFrame_scripts/
            |        1_en_idx.sh            STAR index, EnFRAME01
            |        en_run.sb (or 2_en_aln.sh)
            |                               STAR: unmapped reads -> E. necator
            |                                |
            |                         Pathogen BAM files
            |                                |
  3_vi_cnt.sh / vi_cnt_only.sb     3_en_cnt.sh / en_cnt_only.sb
  featureCounts, host              featureCounts, pathogen
            |                                |
  Host count matrix                Pathogen count matrix
            |                                |
            +---------------+----------------+
                            |
  HPC/sequential/flagstat_qc.sb       samtools flagstat on all BAM files
                            |
  ====================== Local analysis (R) ======================
                            |
  Analysis/01_deseq2/                 ComBat batch correction, DESeq2
                            |
  Analysis/02_wgcna/                  WGCNA co-expression modules
                            |
            +---------------+----------------+
            |                                |
  Analysis/03_go_kegg/             Analysis/04_effectorp/
  GO and KEGG enrichment           SignalP 6 + EffectorP 3
  for each module                  effector prediction (pathogen)
            |                                |
            +---------------+----------------+
                            |
  Analysis/05_figures/                Heatmaps, timelines, pathway maps,
                                      alignment plots, MLO panels
```
The pathogen genome is the EnFRAME01 assembly (GenBank GCA_024703715.1).

## Alignment strategy

The pipeline uses a sequential, host-first strategy. STAR aligns all reads to
the Chardonnay genome first. STAR then aligns the reads that did not map to the
host to the *E. necator* genome. featureCounts counts read pairs on exons,
summarized by `gene_id`. The `-C` option excludes chimeric pairs.

## Scripts

### HPC (SLURM)

| Script | Step |
|---|---|
| `HPC/config.yaml` | Paths and settings for the QC and trimming steps (bash variables) |
| `HPC/0_Lifroff_pinot_chalad.sh` | Liftoff of the Pinot Noir annotation to Chardonnay |
| `HPC/1_checking_md5_raw_files.sh` | MD5 check of the raw FASTQ files |
| `HPC/1.1_running_fastQC_raw.sh` | FastQC on the raw reads |
| `HPC/2_fastp_trimming.sh` | fastp trimming, then FastQC on the clean reads |
| `HPC/sequential/Vi_chardonay_scripts/0_vi_cfg.yaml` | Paths and settings for the host step (bash variables) |
| `HPC/sequential/Vi_chardonay_scripts/1_vi_idx.sh` | STAR index for Chardonnay |
| `HPC/sequential/Vi_chardonay_scripts/vi_run.sb` | STAR alignment to Chardonnay, one array task per sample |
| `HPC/sequential/Vi_chardonay_scripts/2_vi_aln.sh` | Same alignment as a single loop over all samples |
| `HPC/sequential/Vi_chardonay_scripts/3_vi_cnt.sh`, `vi_cnt_only.sb` | featureCounts for the host |
| `HPC/sequential/EnFrame_scripts/en_config.yaml` | Paths and settings for the pathogen step (bash variables) |
| `HPC/sequential/EnFrame_scripts/1_en_idx.sh` | STAR index for EnFRAME01 |
| `HPC/sequential/EnFrame_scripts/en_run.sb` | STAR alignment of host-unmapped reads, one array task per sample |
| `HPC/sequential/EnFrame_scripts/2_en_aln.sh` | Same alignment as a single loop over all samples |
| `HPC/sequential/EnFrame_scripts/3_en_cnt.sh`, `en_cnt_only.sb` | featureCounts for the pathogen |
| `HPC/sequential/flagstat_qc.sb` | samtools flagstat on the host and pathogen BAM files |

### Analysis

| Folder | Script | Step |
|---|---|---|
| `01_deseq2` | `Erynecombat_edgeR_main.R` | Pathogen: PCA, ComBat, DESeq2 contrasts |
| `01_deseq2` | `chardnay_combat_edgeR_main.R` | Host: PCA, ComBat, DESeq2 contrasts, infected vs mock |
| `02_wgcna` | `WGCNA_eryne.R` | Pathogen co-expression modules |
| `02_wgcna` | `WGCNA_chardonnay.R` | Host co-expression modules |
| `02_wgcna` | `WGCNA_eryne_effectors.R` | Network of the effector genes only (run after `WGCNA_eryne.R`) |
| `03_go_kegg` | `build_chardonnay_annotation.R` | Host GO and KEGG annotation table (run first for the host) |
| `03_go_kegg` | `GO-analysis_eryne.R`, `GO-analysis_chardonnay.R` | topGO enrichment for each module |
| `03_go_kegg` | `KEGG-analysis_eryne.R`, `KEGG-analysis_chardonnay.R` | KEGG over-representation for each module |
| `03_go_kegg` | `go_kegg_barplot_eryne.R`, `go_kegg_barplot_chardonnay.R` | GO and KEGG bar charts |
| `03_go_kegg` | `kegg_pathway_maps_eryne.R`, `kegg_pathway_maps_chardonnay.R` | KEGG pathway maps with module genes colored |
| `04_effectorp` | `effectorp_01_predict.sh` | SignalP 6 and EffectorP 3 on the full pathogen proteome |
| `04_effectorp` | `effectorp_02_annotate.R` | Join effectors with modules and DESeq2 results |
| `04_effectorp` | `effectorp_03_heatmap.R` | Effector expression heatmaps |
| `05_figures` | `module_vst_heatmap.R` | VST expression heatmap for each module |
| `05_figures` | `temporal_atlas_timeline.R` | Host and pathogen timeline across the 8 time points |
| `05_figures` | `kegg_pathway_gene_boxes.R` | Table of module genes for each KEGG map box |
| `05_figures` | `kegg_pathway_map_magenta_map00770.R` | Pantothenate and CoA map for one pathogen module |
| `05_figures` | `generate_alignment_plots.R` | Stacked bar charts of host, pathogen and unmapped reads |
| `05_figures` | `build_MLO_timecourse.py` | Time course of the 12 Chardonnay MLO genes |
| `05_figures` | `build_MLO_susceptibility4_panel.py` | Panel of the four significant MLO genes |

## Software

- HPC: STAR 2.7.11b, SAMtools 1.19.2, FastQC 0.12.1, fastp, Liftoff,
  featureCounts (Subread).
- R: DESeq2, sva (ComBat), edgeR, WGCNA, topGO, clusterProfiler, pathview,
  tidyverse, patchwork.
- Python: pandas.
- SignalP 6.0 and EffectorP 3.0 are not in this repository. SignalP 6.0 needs
  an academic license from DTU. Install both tools from their own sources.

## Data

The raw reads are in the NCBI Sequence Read Archive under BioProject
[PRJNA1571110](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1571110).
