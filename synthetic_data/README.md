# Synthetic data

**Everything in this folder is synthetic.** None of it was measured, and it
does not reflect any experimental result. It exists so that the pipeline can be
run and tested without the unpublished data.

## What is real and what is invented

| Item | Source |
|---|---|
| Protein accessions, UniProt entry names, gene symbols, protein names, masses | Real, from UniProtKB (rat, taxon 10116); see `reference/proteins_used.tsv` |
| Peptide sequences, start positions, phosphosite positions | Random |
| Areas (intensities), significance values, ratios, retention times, quality scores | Random |

Every generated table ends with a column `Data_type` whose value is
`synthetic`. Protein descriptions are in the usual UniProt style. Phosphosite
labels such as `G3bp1_S123` refer to random positions and have no biological
meaning.

## Layout

The files follow the column layout of a PEAKS Online label-free quantification
export (three replicates per group, control versus stress):

```
synthetic_data/
  generate_synthetic_data.R      generator (base R, fixed seed)
  reference/proteins_used.tsv    UniProtKB entries used
  Rat_SP_for_priority.txt        SwissProt accessions among them
  knownSG_rat_orthologs.txt      stress-granule gene list (reference list, not data)
  HS_phosph/  H2O2_phosph/  Arsenite_phosph/  DEX_phosph/
    lfq.peptides.csv
    lfq.proteins.csv
    lfq.protein-peptides.csv
    README_SYNTHETIC_DATA.txt
```

All four conditions have example data: heat shock (HS), H2O2, arsenite and
dexamethasone (DEX).

The stress-granule gene list is the reference list used in the real analysis:
about 150 human stress-granule-associated proteins identified by proximity-based
mapping (Markmiller et al., 2018; Youn et al., 2018), mapped to 373 rat gene
entries by the author. See `docs/methods.md` for the references.

## Cases covered

The data deliberately include phosphopeptides detected in all six samples,
only in control, only under stress, and in only some samples; peptides with one
to three phosphosites and with other modifications (carbamidomethylation,
methionine oxidation, lysine acetylation); non-phosphorylated peptides;
positional isomers; peptides shared between two proteins; SwissProt and TrEMBL
entries; two phosphopeptides without a start position; and a few very large
changes that exceed the plot cut-offs.

Peptides with one or two missing values within a group are excluded by the
pipeline by design; the synthetic data contain such peptides so that this
behaviour is exercised.

## Regenerating

From the repository root:

```
Rscript synthetic_data/generate_synthetic_data.R
```

## UniProtKB entries

UniProtKB data are available under CC BY 4.0
(<https://www.uniprot.org/help/license>). The entries were retrieved through
the UniProt REST API on 30 November 2026.
