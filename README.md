# Coral Microbiome — *Leptogorgia* spp. (Canary Islands)

Amplicon sequencing pipeline and downstream analyses for the microbial and eukaryotic communities associated with two gorgonian coral species across four sampling zones in the Canary Islands.

---

## Species and sampling sites

**Species:** *Leptogorgia viminalis* and *Leptogorgia ruberrima*

**Sampling zones:**
- Los Gigantes (Tenerife)
- Santa Úrsula (Tenerife)
- Taliarte 1 (Gran Canaria 1)
- Taliarte 2 (Gran Canaria 2)

Samples were classified by health status: **Poor**, **Intermediate**, and **Healthy**.

---

## Analyses

### 16S — Bacterial and Archaeal microbiome
- Taxonomy: **SILVA v138.2**
- ASV inference with **DADA2** (V3-V4 region)
- Chimera removal and taxonomic assignment
- Filtering of chloroplast and mitochondrial sequences
- Composition bar plots at Order, Family and Genus level
- Bubble plots: mean relative abundance (bubble size) × prevalence (outer ring), coloured by Phylum
- Abundance tables per sample and grouped by health status
- **DESeq2** differential abundance (Wald test, BH correction):
  - By health status: Poor vs Healthy, Poor vs Intermediate, Intermediate vs Healthy
  - By zone: pairwise Wald tests + global LRT with heatmaps
- **Alpha diversity**: Shannon, Simpson, Observed, Chao1, ACE
- **Beta diversity**: Bray-Curtis and Jaccard distances + ordination plots
- **PERMANOVA**: global multifactorial test + marginal tests for Species, Zone and Treatment

### 18S — Eukaryotic microbiome
- Taxonomy: **PR2 v5.1.1**
- ASV inference with **DADA2** (V4 region)
- Two datasets analysed in parallel: full eukaryotic community and Metazoa-filtered
- Composition bar plots at Order, Family and Genus level
- Bubble plots at Order level with two colour schemes:
  - Coloured by **Class**
  - Coloured by **Division**
- Abundance tables per sample and grouped by health status
- **DESeq2** differential abundance (same comparisons as 16S), adapted to PR2 taxonomy ranks (Supergroup → Division → Class → Order → Family → Genus)
- **Alpha diversity**: Shannon, Simpson, Observed, Chao1, ACE
- **Beta diversity**: Bray-Curtis and Jaccard + ordination plots
- **PERMANOVA**: global multifactorial test + marginal tests for Species, Zone and Treatment

---

## Notes

- Raw FASTQ files and output files (plots, CSVs) are not included in this repository.
- In each amplicon directory (16S, 18S), the `coralcheck` script should be run first, as it prepares the data required by the remaining scripts.
