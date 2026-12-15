# Shared genetic architecture of hepato-biliary-pancreatic diseases: a cross-disease post-GWAS workflow

[![Licence: MIT](https://img.shields.io/badge/licence-MIT-blue.svg)](LICENSE)
![Python 3](https://img.shields.io/badge/Python-3-3776AB.svg)
![Tools](https://img.shields.io/badge/tools-PLINK%201.9%20%7C%20LDSC%20%7C%20MAGMA%201.10%20%7C%20S--PrediXcan-4EAA25.svg)
![Genome build GRCh37](https://img.shields.io/badge/genome-GRCh37-lightgrey.svg)
![Paper: in preparation](https://img.shields.io/badge/paper-in%20preparation-yellow.svg)

Analysis code for the project **HBP GWAS Cross-Disease Gene Sharing** (manuscript in preparation).

The workflow asks whether six hepato-biliary-pancreatic (HBP) diseases share genetic risk, and which genes carry that sharing. It starts from public European-ancestry GWAS summary statistics, harmonises them to GRCh37, estimates SNP heritability and genetic correlation with LD Score regression, defines independent lead variants and cross-trait loci, collects gene-level evidence from regulatory eQTL mapping, MAGMA and S-PrediXcan, and tests whether the resulting cross-disease gene catalogue is larger than expected under conditional permutation nulls. Tissue enrichment and a STRING functional-association network complete the analysis. The HBP axis is treated as a hypothesis to be tested, not an assumed result.

## Traits

Six core diseases form the confirmatory panel. Hepatocellular carcinoma (HCC) is carried as an annotation-only malignant extension and is excluded from every core-disease count. Accessions are from [`metadata/file_access_manifest.tsv`](metadata/file_access_manifest.tsv) and sample sizes from [`config/ldsc_traits.tsv`](config/ldsc_traits.tsv).

| Trait | Role | GWAS Catalog accession | Cases | Controls |
|---|---|---|---|---|
| NAFLD-coded phenotype used as a MASLD proxy | core | GCST90091033 | 8,434 | 770,180 |
| All-cause liver fibrosis and cirrhosis | core | GCST90319877 | 15,225 | 1,564,786 |
| Gallstone disease | core | GCST90128518 | 28,627 | 348,373 |
| Acute pancreatitis | core | GCST90255375 | 10,630 | 844,679 |
| Primary biliary cholangitis (PBC) | core | GCST90061440 | 8,021 | 16,489 |
| Primary sclerosing cholangitis (PSC) | core | GCST004030 | 2,871 | 12,019 |
| Hepatocellular carcinoma | malignant extension, annotation only | GCST90809296 | 3,748 | 1,861,536 |

Chronic pancreatitis and alcohol-related liver disease were considered and excluded from the final design ([`config/traits.yaml`](config/traits.yaml)).

## Workflow

```
GWAS Catalog summary statistics ─► 01 download ─► 03 harmonise to GRCh37
                                                        │
             ┌──────────────────────────────────────────┼───────────────────────────┐
             ▼                                          ▼                           ▼
   04–05 LDSC h² and rg                     06 PLINK clumping (EUR)      08–09 MAGMA gene analysis
                                                        │                           │
                                            07 trait loci and 500-kb     10–11 S-PrediXcan
                                               cross-trait clusters         (GTEx v8 elastic net)
                                                        │                           │
                                            02 LDproxy regulatory leads             │
                                                        │                           │
                                                        └────────► 12 cross-disease gene catalogue
                                                                                    │
                                             ┌──────────────────────┬───────────────┤
                                             ▼                      ▼               ▼
                                  13 conditional permutation  14 GTEx v8 tissue  15 STRING network
                                     nulls, leave-pair-out       enrichment         and consensus hubs
```

## Contents

| Folder or file | What it holds |
|---|---|
| [`scripts/`](scripts/) | Numbered phase entry points (`01`–`15`); each calls one implementation in `workflow_src/` |
| [`workflow_src/`](workflow_src/) | Analysis implementations (Python and Bash) |
| [`config/`](config/) | Trait panel and eligibility rules ([`traits.yaml`](config/traits.yaml)) and per-analysis trait tables |
| [`metadata/`](metadata/) | GWAS accessions, download and file-access manifests, LD reference and TWAS model records |
| [`MANIFEST.tsv`](MANIFEST.tsv) | SHA-256 checksums of the files as first committed |
| [`CITATION.cff`](CITATION.cff) | Citation metadata for the software |

Each phase, as read from the code:

| Script | Implementation | Purpose | Main input | Main output |
|---|---|---|---|---|
| [`01_download_inputs.py`](scripts/01_download_inputs.py) | [`download_inputs.sh`](workflow_src/download_inputs.sh) | Download GWAS Catalog summary statistics and GTEx v8 elastic-net prediction models | `metadata/file_access_manifest.tsv` | `data_raw/<trait>/<accession>/`, `data_raw/reference/predictdb/` |
| [`02_download_ld_proxies.py`](scripts/02_download_ld_proxies.py) | [`ld_proxies.py`](workflow_src/ld_proxies.py) | Query LDlink LDproxy (CEU) around each regulatory lead variant | `results/gene_integration_expanded/regulatory/regulatory_query_leads.tsv` | LDproxy tables under `results/gene_integration_expanded/regulatory/` |
| [`03_harmonise_gwas.py`](scripts/03_harmonise_gwas.py) | [`harmonise.py`](workflow_src/harmonise.py), with [`qc_gwas_files.py`](workflow_src/qc_gwas_files.py) | Streaming QC and harmonisation of each study to GRCh37 | `data_raw/`, `metadata/*_manifest.tsv` | `data_processed/harmonised/<trait>.grch37.canonical.tsv.gz` |
| [`04_run_ldsc.py`](scripts/04_run_ldsc.py) | [`ldsc.sh`](workflow_src/ldsc.sh) | Munge, estimate observed-scale h², then pairwise rg for traits that pass the heritability gate | harmonised files, `config/ldsc_traits.tsv` | `results/ldsc/h2/`, `results/ldsc/rg/` |
| [`05_compile_ldsc.py`](scripts/05_compile_ldsc.py) | [`ldsc_summary.py`](workflow_src/ldsc_summary.py) | Parse rg logs into matrices with multiple-testing correction | `results/ldsc/rg/` | rg matrices and QC records under `results/qc/` |
| [`06_identify_lead_loci.py`](scripts/06_identify_lead_loci.py) | [`locus_clumping.sh`](workflow_src/locus_clumping.sh) | PLINK clumping against the 1000 Genomes EUR panel | clump inputs, `config/locus_traits.tsv` | `results/loci/clumping/<label>/` |
| [`07_build_shared_loci.py`](scripts/07_build_shared_loci.py) | [`loci.py`](workflow_src/loci.py) | Per-trait locus architecture and 500-kb cross-trait clusters | clump results, per-trait significant-variant files | `results/primary/loci/final/` |
| [`08_prepare_magma_inputs.py`](scripts/08_prepare_magma_inputs.py) | [`magma_inputs.py`](workflow_src/magma_inputs.py) | Write SNP, P and N files for MAGMA | harmonised files | `data_processed/magma/pval/` |
| [`09_run_magma.py`](scripts/09_run_magma.py) | [`magma.sh`](workflow_src/magma.sh) | MAGMA gene analysis with a 10-kb window and a gene-body (0-kb) sensitivity | MAGMA P-value files, NCBI37.3 gene locations | `results/magma/gene/primary_10kb/`, `results/magma/gene/sensitivity_body_only/` |
| [`10_prepare_twas_inputs.py`](scripts/10_prepare_twas_inputs.py) | [`twas_inputs.py`](workflow_src/twas_inputs.py) | Allele-aligned, signed-Z inputs for S-PrediXcan, one trait per call | harmonised file, PredictDB model databases, EUR allele frequencies | file given by `--output` |
| [`11_run_twas_spredixcan.py`](scripts/11_run_twas_spredixcan.py) | [`spredixcan.sh`](workflow_src/spredixcan.sh) | S-PrediXcan across GTEx v8 tissues | TWAS inputs, `config/twas_analysis.tsv` | `results/twas/raw/` |
| [`12_integrate_gene_evidence.py`](scripts/12_integrate_gene_evidence.py) | [`gene_catalogue.py`](workflow_src/gene_catalogue.py) | Combine regulatory eGene, MAGMA and TWAS evidence; a catalogue gene needs qualifying evidence in at least two core diseases | expanded evidence summaries | `results/primary/gene_integration/` |
| [`13_run_null_models.py`](scripts/13_run_null_models.py) | [`null_models.py`](workflow_src/null_models.py) | Conditional permutation nulls and leave-pair-out decomposition | gene catalogue, MAGMA and TWAS summaries | `results/primary/null_models/`, `results/leave_pair_out/` |
| [`14_run_tissue_enrichment.py`](scripts/14_run_tissue_enrichment.py) | [`tissue_enrichment.py`](workflow_src/tissue_enrichment.py) | MAGMA gene-property analysis across 54 GTEx v8 tissues, with a TWAS overlay | MAGMA `.genes.raw` files, GTEx v8 median TPM table | `results/tissue_enrichment/gtex_v8_magma_twas/` |
| [`15_run_string_network.py`](scripts/15_run_string_network.py) | [`string_network.py`](workflow_src/string_network.py), with [`analyze_ppi_hubs.py`](workflow_src/analyze_ppi_hubs.py) | STRING network centralities, consensus hubs and robustness checks | STRING network files in `results/primary/network/string_score400_api/` | `results/primary/network/analysis/` |

## Quick start

**Requirements.** macOS or Linux; Python 3 with `numpy`, `pandas`, `scipy` and `networkx` (pinned to 3.6.1 in [`requirements.txt`](requirements.txt)); Bash; and PLINK 1.9, LDSC, MAGMA 1.10 and MetaXcan/S-PrediXcan installed separately.

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
```

LDSC ships its own environment and should be installed from its own requirements, not from this file. The scripts look for the tools inside the project tree:

| Tool | Expected location |
|---|---|
| LDSC | `software/ldsc-cbiit/`, with its virtual environment at `software/ldsc-env/` |
| PLINK 1.9 | `software/plink/plink` |
| MAGMA 1.10 | `software/magma/v1.10/magma` |
| MetaXcan 0.8.1 | `software/metaxcan-v0.8.1/`, with its Python environment at `software/envs/metaxcan-0.8.1/` |

A different layout requires editing the corresponding file in `workflow_src/`.

**Run the phases** from the repository root, in order:

```bash
python3 scripts/01_download_inputs.py
python3 scripts/02_download_ld_proxies.py
python3 scripts/03_harmonise_gwas.py
python3 scripts/04_run_ldsc.py
python3 scripts/05_compile_ldsc.py
python3 scripts/06_identify_lead_loci.py
python3 scripts/07_build_shared_loci.py --help      # needs --traits, --clump-dir, --gws-dir, --qc-blocks, --output-dir
python3 scripts/08_prepare_magma_inputs.py --help   # needs --project-root, --traits, --output-dir, --manifest
python3 scripts/09_run_magma.py
python3 scripts/10_prepare_twas_inputs.py --help    # one trait per call; needs --trait, --model-db, --output, --qc-output
python3 scripts/11_run_twas_spredixcan.py
python3 scripts/12_integrate_gene_evidence.py
python3 scripts/13_run_null_models.py
python3 scripts/14_run_tissue_enrichment.py
python3 scripts/15_run_string_network.py
```

Phases 07, 08 and 10 stop unless the arguments shown are supplied. Phase 03 accepts `--dry-run`. Large GWAS and reference files are processed sequentially to limit peak disk and memory use.

**Public reference files**, obtained separately and kept outside version control:

- European 1000 Genomes Phase 3 LD scores and regression weights for LDSC
- European 1000 Genomes Phase 3 PLINK files for clumping and MAGMA
- NCBI37.3 gene location file for MAGMA
- GTEx v8 elastic-net prediction models and covariances for S-PrediXcan
- GTEx v8 median gene TPM table for the tissue gene-property analysis
- an allele-frequency file at `data_processed/twas/reference/1000G_EUR_GRCh37.frq`, produced with `plink --freq` on the EUR panel

LDproxy annotation needs a personal LDlink API token at runtime:

```bash
export LDLINK_TOKEN="your_token"
```

Tokens, raw GWAS files, reference panels and generated outputs are excluded by [`.gitignore`](.gitignore).

## Principal thresholds

The full parameter record is in [`config/`](config/).

- Genome-wide significance: P < 5 × 10⁻⁸
- PLINK clumping: 1,000 kb and r² < 0.10
- Trait locus window: 250 kb; cross-trait clusters: 500-kb gap, single linkage
- Positional gene annotation flank: 250 kb
- Extended MHC: chr6:25,000,000–34,000,000 (GRCh37)
- LDSC: heritability Z ≥ 4 for the primary analysis; rg significance at Bonferroni P < 0.05/10
- LDproxy: CEU, GRCh37, ±500 kb, r² ≥ 0.80
- MAGMA: 10-kb window, SNP-wise mean model, Bonferroni per trait, 0-kb gene-body sensitivity
- Catalogue membership: eGene from a genome-wide significant variant or CEU proxy (r² ≥ 0.8); MAGMA and TWAS at phenotype-level BH FDR q < 0.05; TWAS model coverage ≥ 0.80
- STRING minimum interaction score: 0.400
- Consensus hub: top decile, ties included, in at least three of four centrality measures
- Conditional permutation nulls: 100,000 iterations, seed 20260823

## Reference run

The reference run produced 410 independent lead records, 13 cross-trait proximity clusters, 5 of 10 significant genetic correlations, 465 MHC-inclusive and 120 non-MHC cross-disease genes, 324 disease–tissue tests with 12 MHC-inclusive and 7 non-MHC significant, and a STRING network of 320 mapped proteins and 1,628 edges whose 285-node largest connected component yielded 17 consensus hubs. The counts of 410 lead records and 13 clusters (phase 07) and 98 PredictDB model files (phase 01) are enforced as stop checks in the code; the other values are not checked automatically.

## Notes and limitations

- **Not end to end.** These are the download, analysis and results-generating phases. Figure and table code, and the validation, audit and parameter-sensitivity steps of the production run, are not included. Several phases need intermediate files that no script here produces:
  - phase 02 needs the regulatory lead table;
  - phase 07 needs the per-trait significant-variant files;
  - phase 12 needs the expanded regulatory, MAGMA and TWAS evidence summaries;
  - phases 13 and 14 need the compiled MAGMA summary (`results/magma/summary/all_gene_results_primary.tsv`), and phase 14 also the compiled TWAS summaries (`results/twas_integrated/summary/`);
  - phase 15 needs STRING network files retrieved separately into `results/primary/network/string_score400_api/`.
- **Fragile download check.** Phase 01 reads the PredictDB folder listing and stops unless it finds exactly 98 model files, so it will fail if that listing changes.
- **Shipped provenance is overwritten.** Phases 01 and 09 rewrite manifests that are committed here, so a first run replaces the shipped records. Keep a copy if you need them.
- **Ancestry and build.** All analyses use European-ancestry summary statistics, GRCh37 coordinates and European LD references, and do not transfer to other ancestries without matching references.
- **Interpretation.** The workflow prioritises genes supported by public genetic, transcriptomic and network resources. It does not establish that a prioritised gene causes HBP disease, that a tissue is causal, or that a shared locus reflects a shared causal variant. Prioritised loci are candidates for colocalisation and functional follow-up.

## Citation

Manuscript in preparation; the citation will be added on publication. Until then, please cite the software using [`CITATION.cff`](CITATION.cff).

## Contact

Dr Mia Yang Ang, Sunway University, Malaysia. Please use [GitHub Issues](../../issues) for questions about the code.

## Licence

The code is released under the [MIT License](LICENSE). The repository contains no GWAS summary statistics; public datasets downloaded by the workflow keep their original terms of use.
