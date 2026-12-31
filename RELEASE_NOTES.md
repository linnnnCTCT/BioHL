# BioHL public reference snapshot

Source: current BioHL main, commit 3949eed17f5dbc655631d4dea2afbad8c987117b. The exact preceding snapshot was reconstructed from its Git tree; three current files were overlaid and matched their published Git object hashes. This package contains a standalone file snapshot without the research repository's Git history, unrelated branches, remote configuration or author email metadata.

All numeric scores, final predictor programs and parameters are unchanged. Historical links to private repositories have been replaced by publicly releasable recovered documents or historical commit identifiers. Some older nucleosome procedures require access to the original history; a local authorized checkout can be supplied through BIOHL_HISTORICAL_REPO. Historical evidence hashes describe original archived bytes; changes and release digests are recorded in RELEASE_CHANGES.tsv and RELEASE_SHA256SUMS.

## Source and redistribution review

- Array Melt: Ke et al. (2025), https://doi.org/10.1038/s41467-025-60455-4 and https://doi.org/10.5281/zenodo.15299579, CC BY 4.0 data. Raw experimental data are obtained from their original source. ViennaRNA parameters are obtained under the upstream licence.
- MFASS: Chong et al. (2019), https://pmc.ncbi.nlm.nih.gov/articles/PMC6599603/ and https://github.com/KosuriLab/MFASS. No blanket licence over upstream assay inputs is presumed; source tables and raw sequence windows are not mirrored. The package retains derived predictions, public identifiers, and original reconstruction code.
- MegaScale: https://doi.org/10.1038/s41586-023-06328-6, ThermoMPNN software https://github.com/Kuhlman-Lab/ThermoMPNN (MIT); data rights are separately recorded. The restricted double-mutant submissions and per-record outputs are not included.
- Nucleosome: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE13622; the source accession, original code, and aggregate commitments are retained, not the individual assay membership or original measurement tables.
- Secondary structure: published structural inputs are retrieved from the original source; sealed author rules, individual records and outputs remain excluded under the study protocol.
- EternaBench: https://github.com/eternagame/EternaBench (MIT software; external data have separate terms), https://doi.org/10.1038/s41592-022-01605-0. The original licence notice and aggregate-only results scope are preserved; no private test labels, per-item test outputs or custody keys are intended to be distributed.

Publicly accessible source data do not automatically grant republication rights. This public snapshot preserves original source acknowledgements and third-party notices, excludes the restricted staging branch, and does not include the source repository's Git history. It does not grant a licence over third-party material. Publication of the snapshot does not grant additional reuse rights. The licence for original BioHL material remains pending; third-party rights and outstanding permissions are unchanged.

## Verification

Run python3 verify.py at the repository root to verify aggregate scores, references, figures and documentation links. This is a reporting consistency check, not an end-to-end inference run. Each study's reconstruction and replay coverage is documented separately.

## Public documentation update (2026-12-31)

The two overview pages, summary figure and aggregate verifier were revised together to show both HL strategies, same-test comparisons and separately reported literature results. No data tables, historical predictions, fitted parameters or original experiment logs were modified. New documentation/figure records in RELEASE_CHANGES.tsv use the previous public snapshot as source (a dash denotes a newly created file).
