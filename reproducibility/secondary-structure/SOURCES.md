# Source snapshots, grouping and evaluation

Use this map with the [preregistration](original/PREREG.md) and the [initial audit](evidence/REPORT.md). The study covers retrospective annotation of existing, screened botanical X-ray chains. It carries no claim of suitability for other proteins or applications.

## Source inventory

[freeze.json](evidence/freeze.json) contains 19 source-file digests, code hashes, counts and three separate commitments. The material is identified by the original snapshot and its bytes. A live URL alone cannot establish a match.

| Source and attribution | Original input | Archived code |
|---|---|---|
| [wwPDB](https://www.wwpdb.org/about/usage-policies), CC0 | PDB index `entries.idx` and compressed divided mmCIF files | [metadata.py](original/metadata.py) and [collect.py](original/collect.py) |
| [PDBe SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/quick.html), [PDBe policy](https://www.ebi.ac.uk/pdbe/about/public-data-access-statement), CC0 | PDB 51.26 / UniProt 2026.04. The four gzip TSV inputs are taxonomy, uniprot, pfam and cath_uniprot. | [metadata.py](original/metadata.py) |
| [UniProt Consortium reference proteomes](https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/README), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | Release 2026_04. Twelve reference FASTA archives and `ref_readme.txt`. The 3702 reference is stored as `ara.fa.gz`. | [plants.py](original/plants.py) names the public reference proteome IDs. |
| [CATH 4.4.0](https://www.cathdb.info/wiki/doku/?id=wiki%3Asite_notice), I. Sillitoe, N. Dawson, T. Lewis, D. Lee, J. Lees, C. Orengo and colleagues, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | Domain classification and lengths from `cath.txt` | [groups.py](original/groups.py) |

The source team filtered and aligned the inputs, derived annotations, grouped related proteins and computed aggregates. This copy includes no external sequence, coordinate, classification or mapping files. The attribution and license references describe the upstream sources. No new license is granted by this copy.

The source scripts assume the historical `private/meta` directory. The initial download commands for all metadata files were not preserved in tracked code. The original FASTA downloader refers to `current_release`, and wwPDB entries can change. The exact historical snapshots may no longer be available at those paths. No source was fetched again for this recovery.

## What the original scripts did

1. [plants.py](original/plants.py) and [metadata.py](original/metadata.py) handled the reference proteomes and source, structure and mapping filters. [collect.py](original/collect.py) checked the original screened accession ordering and retrieved eligible deposited structures. Its numeric allowlists refer to the pre-QC screen. They do not encode the final split.
2. [inspect_native.py](original/inspect_native.py) checked native intervals, coordinates, breaks and masks. [groups.py](original/groups.py) used transitive links over shared annotations, exact overlaps and pairwise similarities. [freeze.py](original/freeze.py) assigned whole components and froze a nine-chain panel within TEST. The [cross-split audit](evidence/cross-lock.json) and [background check](evidence/background-lock.json) are from [audit.py](original/audit.py) and [background.py](original/background.py). Many test chains have species represented in TRAIN. Distant homology and prior model exposure cannot be excluded.
3. [gold.py](original/gold.py) used MDTraj 1.11.2 to derive DSSP from observed coordinates. H/G/I map to H, E/B to E, and T/S/blank to C. It checked that mapping against the simplified option and compared assignments with depositor ranges. These labels are coordinate-derived annotations. The two DSSP options share an implementation. [separate.py](original/separate.py) produced the private training packet.
4. [baselines.py](original/baselines.py) contains the fitted controls. The original [fixed_predictions](evaluation/fixed_predictions.py.txt) function shows the scope of each method. The controls saw rows with `id`, `seq` and `L`. The rule received only the original sequence. [score.py](original/score.py) parses D's inclusive segment endpoints and handles invalid responses.
5. In [score.py](original/score.py), `single` uses separate truth and prediction maps keyed by the anonymous ID. Rows provide `id`, `seq`, `count`, `group`, `length_bin`, `class` and `tax`. Masked truth positions marked with a hyphen are excluded. `summary` pools positions or gives equal weight to proteins or groups. Macro-F1 averages H, E and C, assigning zero when a class has a zero denominator. The [final calculation](evaluation/calculate.py.txt) reused existing DEV receipts for E0 and E-15. [Paired analysis](evaluation/paired_items.py.txt) used 10,000 whole-group bootstrap draws with seed 20261230. [Cell](evaluation/cell.py.txt) and [result checks](evaluation/verify_results.py.txt) document the original aggregate audit.

| Scope | Chains | Groups | Scored positions |
|---|---:|---:|---:|
| TRAIN | 80 | 24 | 19,668 |
| DEV | 22 | 12 | 6,169 |
| TEST | 28 | 18 | 7,942 |
| D panel, included in TEST | 9 | 9 | 2,330 |

## Which digests an authorized custodian can compare

- `freeze.json / files` covers the exact bytes of the 19 files above. `archive_index` is the digest of a canonical sorted list of the SHA-256 digests of all archived compressed coordinate files. This includes the retrieved material before final chain selection.
- `manifest_sha256` binds the entire private `lock.json`, including the assignments and their private record contents. Its value is `9ed5598f943d75e25f08b5935cef81caf5720d113c4eb32fc34d448498c7f3d9`. `inputs_sha256` binds the exact D input TSV before display formatting. The original canonical JSON uses sorted keys, ASCII escaping, compact separators and a trailing LF.
- [gold-lock.json](evidence/gold-lock.json) binds the derived label file by `8e6097a4c00bef95740d415ac47ec3660d76a9a25793a9ffe2d4f1f11515b26a`. [forecasts-commitment.json](evidence/forecasts-commitment.json) binds the joint forecast payload by `fa524cf9ef3beeba79fab9a56ceb5551d9dbfc7457dbb4ab3a13573aa92bfd84`.
- Individual structures, role packets, identifiers, mappings, split rows, private labels, predictions, secret material and logs remain outside the repository. An independent audit of these commitments needs authorized access to the corresponding originals. A missing or mismatched source prevents a claim of exact reproduction.
