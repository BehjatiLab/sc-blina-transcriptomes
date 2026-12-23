# The cellular basis of blinatumomab non-response in childhood B-cell acute lymphoblastic leukaemia

Code accompanying Hodder *et al.*, *Nature Genetics* (2027).

Archived at Zenodo: [pending]

## Contents

This repository contains the code for:

- **Single-cell data processing** — alignment, quality control, doublet
  identification, normalisation, integration and cell type annotation of the
  childhood leukaemia compendium
- **Non-malignant immune cell analyses** — immune compartment annotation,
  differential cell type composition, TCR/BCR processing and T-cell module
  scoring (Figure 4, Extended Data Figures 9–10)
- **Long-read isoform analysis** — CD19 isoform quantification from single-cell
  Iso-Seq libraries (Figure 3d, Supplementary Table 7)
- **Enzymatic methyl-sequencing (EM-seq) analysis** — differential methylation
  at CpG and promoter level by beta-binomial regression, and integration with
  transcriptional data (Figure 3e, Extended Data Figure 7,
  Supplementary Tables 8–9)

  Please go to methods of paper for remaining analyses, which used widely available tools, including CNMF v1.7.0,
  Regulon analysis wtih SCENIC and Module scoring against MSigDB hallmark gene sets and cureated MHC gene sets
  (see gene lists in Supplementary Table 3)

  Processed and raw gene expression counts are openly available on CELLxGENE

  Raw sequencing data are under controlled access at the European
  Genome-phenome Archive (accession codes in the manuscript Data availability
  statement). Access requests are reviewed by the relevant Data Access
  Committee.

