# Microbiome Abundance Plots (R)

Publication-ready stacked bar plots of **relative abundance** across taxonomic levels (Phylum → Species) for **eukaryota** and **bacteria**.  
Outputs: (a) replicate-level panels faceted by sampling group and (b) 5-bar group summaries (median across replicates). Optional **Top-N species** view.

> **Owner:** Irena-Bio  
> **License:** MIT  
> **DOI:** _to be added after Zenodo release_

---

## Requirements
R ≥ 4.2 (tested on 4.5.1). Packages: `tidyverse`, `readxl`, `colorspace`, `scales`, `rlang`.

Install once:
```r
install.packages(c("tidyverse","readxl","colorspace"))

(That closes the code block and fixes the command.)

Then click **Preview** (top-right), and if it looks good click **Commit changes** (green button).

## 2) Add the rest of the sections (copy–paste)
Right under that, paste these sections to complete the README:

```md
---

## Quick start

### Eukaryota (per level)
Put `phylum.xlsx`, `class.xlsx`, `order.xlsx`, `family.xlsx`, `genus.xlsx`, or `species.xlsx` in this folder and run in RStudio:

```r
# Session → Set Working Directory → To Source File Location
source("phylum_script.R")     # or class_script.R, order_script.R, family_script.R, genus_script.R, species_script.R
