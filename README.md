# HBP GWAS Cross-Disease Gene Sharing

Python-controlled reproducibility workflow for an integrative post-GWAS analysis of six
hepato-biliary-pancreatic traits:

- a coded NAFLD phenotype used as a proxy for metabolic dysfunction-associated steatotic liver disease (MASLD proxy)
- all-cause liver fibrosis and cirrhosis
- gallstone disease
- acute pancreatitis
- primary biliary cholangitis (PBC)
- primary sclerosing cholangitis (PSC)

Hepatocellular carcinoma (HCC) is carried as an annotation-only malignant extension and is
excluded from every core-disease count.

## Analysis outline

The workflow:

- downloads public GWAS summary statistics and the GTEx v8 elastic-net prediction models;
- harmonizes variant identifiers and coordinates to GRCh37;
- estimates observed-scale SNP heritability and all 10 pairwise genetic correlations using LD Score regression;
- identifies independent genome-wide significant lead variants and 500-kb cross-trait proximity clusters;
- annotates regulatory leads using LDproxy;
- runs trait-specific MAGMA gene analyses with a gene-body sensitivity;
- runs S-PrediXcan across GTEx v8 tissues;
- integrates regulatory eGene, MAGMA and S-PrediXcan evidence into a cross-disease gene catalogue;
- tests the catalogue against conditional permutation nulls that preserve phenotype-modality list sizes within method-specific testability strata, and decomposes those nulls by disease pair and disease subset;
- runs MAGMA gene-property analysis across 54 GTEx v8 tissues;
- builds a STRING functional-association network and derives consensus hubs from four centrality measures.

The reference run produced 410 independent lead records, 13 cross-trait proximity clusters,
5 of 10 significant genetic correlations, 465 MHC-inclusive and 120 non-MHC cross-disease
genes, 324 disease-tissue tests with 12 MHC-inclusive and 7 non-MHC significant, and a STRING
network of 320 mapped proteins and 1,628 edges with a 285-node largest connected component
yielding 17 consensus hubs. These values are enforced as quality-control checkpoints where
appropriate.

## Repository layout

```
config/          analysis parameters and per-trait metadata
scripts/         numbered phase entry points
workflow_src/    analysis implementations called by the phase scripts
metadata/        accessions, download manifests and reference records
data_raw/        public GWAS inputs (not committed)
data_processed/  harmonized files and analysis inputs (not committed)
reference/       reference panels and annotation files (not committed)
software/        externally installed tools (not committed)
results/         generated analytical outputs (not committed)
logs/            generated run logs (not committed)
```

## Environment

The analysis was designed for sequential execution on macOS or Linux. Create an isolated
Python environment and install the Python dependencies:

```
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
```

External software is required for the full workflow:

- PLINK 1.9
- LDSC
- MAGMA 1.10
- MetaXcan/S-PrediXcan

LDSC ships its own environment and should be installed from its own requirements rather than
from this file. Tool locations are resolved inside the project tree: LDSC under
`software/ldsc-cbiit/` with its virtual environment at `software/ldsc-env/`, MAGMA at
`software/magma/v1.10/magma`, and MetaXcan under `software/envs/metaxcan-0.8.1/`. A different
layout requires editing the corresponding implementation in `workflow_src/`.

## Numbered workflow

Run phases from the repository root.

```
python3 scripts/01_download_inputs.py
python3 scripts/02_download_ld_proxies.py
python3 scripts/03_harmonise_gwas.py
python3 scripts/04_run_ldsc.py
python3 scripts/05_compile_ldsc.py
python3 scripts/06_identify_lead_loci.py
python3 scripts/07_build_shared_loci.py
python3 scripts/08_prepare_magma_inputs.py
python3 scripts/09_run_magma.py
python3 scripts/10_prepare_twas_inputs.py
python3 scripts/11_run_twas_spredixcan.py
python3 scripts/12_integrate_gene_evidence.py
python3 scripts/13_run_null_models.py
python3 scripts/14_run_tissue_enrichment.py
python3 scripts/15_run_string_network.py
```

Large GWAS and reference files are processed sequentially to limit peak disk and memory use.

## Required public reference files

The workflow expects the following resources to be obtained separately and kept outside
version control:

- European 1000 Genomes Phase 3 LD scores and regression weights for LDSC
- European 1000 Genomes Phase 3 PLINK reference files for clumping and MAGMA
- NCBI37.3 gene location file for MAGMA
- GTEx v8 elastic-net prediction models and covariance files for S-PrediXcan
- GTEx v8 median gene TPM table for the tissue gene-property analysis
- an allele-frequency file at `data_processed/twas/reference/1000G_EUR_GRCh37.frq`, produced with `plink --freq` on the EUR panel

LDproxy annotation requires a personal API token supplied at runtime:

```
export LDLINK_TOKEN="your_token"
```

Tokens, credentials, raw GWAS files, reference panels and generated outputs are excluded by
`.gitignore`.

## Principal thresholds

The complete parameter record is in `config/`. Principal settings are:

- genome-wide significance: P < 5 × 10^-8
- PLINK clumping: 1,000 kb and r2 < 0.10
- trait locus window: 250 kb
- cross-trait cluster gap: 500 kb single linkage
- positional gene annotation flank: 250 kb
- extended MHC: chr6:25,000,000-34,000,000 (GRCh37)
- LDSC significance: Bonferroni P < 0.05/10
- LDproxy: CEU, GRCh37, ±500 kb, r2 >= 0.80
- MAGMA: 10-kb window, SNP-wise mean model, Bonferroni per trait, 0-kb gene-body sensitivity
- STRING minimum interaction score: 0.400
- consensus hub: top decile, including ties, in at least three of four centrality measures
- conditional permutation nulls: 100,000 iterations, seed 20260823

## Scope and known limitations

These are the download, analysis and results-generating phases. Figure and table code is not
included, and neither are the validation, audit and parameter-sensitivity steps of the
production run. The workflow will therefore not reproduce the paper end to end as it stands:

- phase 02 expects the regulatory lead table, phase 07 the per-trait significant-variant files, and phase 12 the expanded evidence tables, none of which is produced here;
- phase 01 reads the PredictDB folder listing and asserts that it finds exactly 98 model files, which will break if that listing changes;
- phases 01 and 09 rewrite manifests that are committed here, so a first run replaces the shipped provenance.

## Interpretation limits

The workflow prioritizes genes supported by public genetic, transcriptomic and network
resources. It does not establish that a prioritized gene causes hepato-biliary-pancreatic
disease, that a tissue is causal, or that any shared locus reflects a shared causal variant.
Prioritized loci are candidates for colocalisation and functional follow-up.
