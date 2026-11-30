# Methods

## Experimental design and sample preparation

PC12 cells underwent neuronal differentiation and were then exposed to one of
four conditions, each compared with its own control group: heat shock (HS),
hydrogen peroxide (H₂O₂), arsenite and dexamethasone (DEX), with three
replicates per group. Cells were lysed, proteins were digested with
trypsin/Lys-C, phosphopeptides were enriched with titanium dioxide (TiO₂), and
the samples were measured by mass spectrometry.

## Data processing in PEAKS Online

Data were processed in PEAKS Online 13 (analysis in March 2026) for peptide and
protein identification and label-free quantification (LFQ).

| Setting | Value |
|---|---|
| Data refinement | Mass correction; chimera association |
| Precursor mass tolerance | 10 ppm |
| Fragment mass tolerance | 0.02 Da |
| Enzyme | Trypsin/Lys-C, semispecific digestion, at most 2 missed cleavages |
| Peptide length | 6-45 residues |
| Fixed modification | Carbamidomethylation (C) |
| Variable modifications | Acetylation (K), oxidation (M), phosphorylation (STY); at most 3 per peptide |
| Sequence database | UniProt rat proteome including TrEMBL (downloaded 12 November 2023) |
| Search option | Deep Learning Boost enabled |
| Identification filters | Peptide FDR 1%; de novo ALC ≥ 50%; protein -10lgP ≥ 0; ≥ 1 unique peptide |
| LFQ | ID-directed; mass tolerance 20 ppm; retention-time shift automatic; feature FDR 1%; charge 1-5; TIC normalisation, retention-time dependent |
| Significance | ANOVA at peptide and protein level |

Three tables were exported per condition: `lfq.peptides.csv` (peptide-level
areas of the six samples, group areas and significance), `lfq.proteins.csv`
(protein descriptions) and `lfq.protein-peptides.csv` (start position of each
peptide in its protein).

## Analysis in R

All steps are implemented in the functions in `R/`; thresholds are set in
`experiment_config.yaml`.

**Phosphopeptides.** Peptides whose PTM annotation contains
"Phosphorylation" are retained. Other modification tags (+57.02, +15.99,
+42.01) are removed from the sequence before phosphosite positions are
determined. Peptides assigned to several proteins are listed once per protein.
Gene names are taken from the `GN=` field of the protein description;
underscores in gene names are replaced by hyphens. Proteins whose accession is
in the list of reviewed rat entries are labelled SwissProt and listed before
TrEMBL entries; both are retained.

**Phosphosite positions.** The start position of each peptide is taken from
`lfq.protein-peptides.csv`; peptides without a start position are removed. The
position of each phosphorylated residue in the protein is the start position
plus its position in the peptide minus one, and is labelled with the residue
(for example `Gene1_S123`). Peptides with several phosphosites are split into
one row per site; each site carries the values of its peptide.

**Detection classes.** A phosphopeptide is classified as detected in all
samples (non-zero area in all six samples), unique to control (all three
control samples non-zero, all three stress samples zero) or unique to stress
(the reverse). Peptides with one or two missing values in a group fit none of
these classes and are excluded by design.

**Fold change and significance.** The fold change is the ratio of the PEAKS
group areas (stress / control); it is reported on a log2 scale. Significance is
the PEAKS ANOVA value (-10lgP), with p = 10^(-Significance / 10). A
phosphosite is classified as

- *unchanged* if p ≥ 0.05 (-10lgP ≤ 13.01);
- otherwise *upregulated* if the fold change is ≥ 2 or the peptide is unique to
  stress, *downregulated* if the fold change is ≤ 0.5 or the peptide is unique
  to control, and *unchanged* in all other cases.

p-values are not adjusted for multiple testing, and the analysis is therefore
exploratory.

**Optional normalisation to protein abundance** (`norm_opt: "norm"`). For
peptides detected in all samples, the control intensities are divided by the
control protein area and the stress intensities by the stress protein area,
both taken from a separate proteome export. Fold changes are recalculated from
the normalised group means, and significance is recalculated with Welch's
t-test on log2 normalised intensities. The examples in this repository do not
use this option.

**Protein groups.** Stress-granule proteins are defined by a list of about 150
human stress-granule-associated proteins identified by proximity-based mapping
(Markmiller et al., 2018; Youn et al., 2018), mapped to 373 rat gene entries by
the author. Microtubule-system proteins (structural proteins, nucleators,
microtubule-binding, end-binding, tubulin-sequestering, severing and transport
proteins) are identified by patterns in gene names and protein descriptions.

**Visualisation.** Volcano plots show -10lgP against log2 fold change; values
beyond the display limits (|log2 fold change| ≥ 5, -10lgP ≥ 60) are drawn at
the plot edge. Venn diagrams show the overlap of regulated genes (pipeline) or
phosphosites (README figures) between conditions, in lighter colours for
upregulated and darker (muted) colours for downregulated sets; the pipeline
also writes the members of each intersection to Excel files. Phosphosite
profiles show the log2 fold change of each site of one protein along its
sequence. Heatmaps show per-peptide z-scores of the six sample intensities,
with rows clustered by `pheatmap` defaults.

## Software

R 4.5.1 with the packages and versions listed in the README. Tests:
`testthat` unit tests (`tests/testthat/`) and a regression test against the
original scripts (`tests/regression/`).

## Synthetic data

The data in `synthetic_data/` were generated by
`synthetic_data/generate_synthetic_data.R` with a fixed random seed. They use
the column layout of the PEAKS Online export and real UniProtKB accessions
and protein names, but peptide sequences, phosphosite positions, intensities
and significance values are random. They do not reflect any experimental
result.

## Limitations

- p-values are unadjusted; the analysis is exploratory.
- No phosphosite localisation score threshold was applied.
- Peptides with one or two missing values in a group are excluded.
- Sample columns are located by position in the PEAKS export (columns 6-11 and
  13-14); a different export layout requires adjustment.
- Phosphosite positions are calculated for the modification tags of the
  search above (+79.97, +57.02, +15.99, +42.01); other modifications would
  require adjustment of the code.
- Each site of a multiply phosphorylated peptide carries the peptide-level fold
  change; sites are not quantified individually.

## References

Markmiller S, Soltanieh S, Server KL, et al. Context-dependent and
disease-specific diversity in protein interactions within stress granules.
*Cell* 2018;172(3):590-604.e13. doi:10.1016/j.cell.2017.12.032. PMID 29373831.

Youn JY, Dunham WH, Hong SJ, et al. High-density proximity mapping reveals the
subcellular organization of mRNA-associated granules and bodies. *Mol Cell*
2018;69(3):517-532.e11. doi:10.1016/j.molcel.2017.12.020. PMID 29395067.
