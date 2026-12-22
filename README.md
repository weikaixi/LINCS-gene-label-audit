# Checking gene labels in LINCS expression exports

A table can retain all its gene names while the values move to different rows. This repository contains the analysis code for *Gene label mismatches in LINCS control exports alter gene rankings in knockout analyses*. It also provides a small command-line tool for checking a pair of expression tables by identifier and by numerical correspondence.

## Try the diagnostic offline

Use Python 3.10 or later with assertions enabled. From the repository root, run these commands in an environment with NumPy. The examples were checked with Python 3.12.14 and NumPy 2.3.5.

```sh
python -m pip install numpy
python -I -B demo.py
python -I -B compare_release.py --reference example/ref.tsv --export example/swap.tsv --anchors example/anchors.txt --atol 0
```

The last command deliberately returns exit code **1** and prints `REVIEW_CONFLICT`. In this synthetic example, genes X and Y have identical values in the two anchor profiles A and B. Their values are swapped in C. The numerical match identifies only Z, which agrees in C. The comparison by identifier detects both displaced values. Use `example/ref.tsv` for both tables and `example/alternate.txt` for the anchors to see a fully resolved match.

## Check your own data

Prepare two UTF-8, tab-separated files with a `feature_id` column followed by one column per profile. The files must contain the same unique feature and profile identifiers, finite numeric values and comparable measurement scales. Use stable identifiers when several genes share a symbol. Put one profile identifier per line in the anchor file, without a header. Keep at least one other profile for validation. Choose an absolute tolerance in the units of the input values.

`compare_release.py` prints a JSON summary. It leaves the supplied files unchanged. The three comparisons answer different questions.

| Output | Interpretation |
| --- | --- |
| `by_id` | Counts all entries that disagree at their declared feature and profile identifiers. |
| `by_subset` | Matches rows using anchor values alone, retains mutually unique pairs and tests these pairs on the remaining profiles. Check the unresolved counts before interpreting the result. |
| `exact_full` | Looks for unique exact matches across all profiles. No profiles remain for a held-out test. |

An exit code of 0 means agreement on the tested pairs. Code 1 indicates a conflict or an unresolved match. Code 2 indicates invalid input. An error shared by both files can escape these checks. The numerical map should never be used to repair a file automatically.

## Run the synthetic tests

These commands use local fixtures and require no provider access.

```sh
python -I -B test_compare.py
python -I -B LINCS_scripts/companion/test_paired02.py
python -I -B LINCS_scripts/initial/reproduction/scripts/test_audit.py
python -I -B LINCS_scripts/initial/reproduction/scripts/test_interface.py
```

## Locate the study scripts

| Directory | Purpose |
| --- | --- |
| `LINCS_scripts/initial/reproduction/scripts/` | Reference file checks, order comparisons, row matching, archived scores, plate and knockout analyses, sensitivity analyses, tables and plotting. |
| `LINCS_scripts/stratified/` | Sampling reconstruction, the additional batch audit, summaries and the independent R calculation. |
| `LINCS_scripts/companion/` and `cross/companion/` | Original copies of the paired-table diagnostic used by the separate analysis directories. |
| `cross/` | GEO and BioStudies checks, RNA sequencing comparisons, alternative matching rules and DepMap release comparisons. |

The command-line summary in `compare_release.py` was added after the study. Use the analysis scripts for the study calculations. The original dependency pins for the first LINCS analysis are in [requirements.txt](LINCS_scripts/initial/reproduction/requirements.txt). Some additional scripts require Requests or R.

## Replaying the study

The numerical study checks require files outside this code repository. Work on a copy of the study archive. Keep the archived directory structure and byte content intact. The extension uses `Code/cross/inputs/`, `Code/cross/observed/`, a checksum manifest and `Code/reviewer02.zip`. The latter contains the stratified inputs and the earlier `initial/SourceTables.zip`. The scripts in this repository are unpacked for inspection. The original verifiers read the archived files in their original locations.

With that archive, run the following from its **Code** directory.

```sh
python -I -B check_extension.py
python -I -B check_extension.py --full
```

The first command checks stored records. The second also runs the earlier checks and a synthetic test, using NumPy and temporary disk space. Neither command retrieves the original expression matrices. Repeating the comparisons from source values requires the specified versions of the upstream inputs. Some retrieval scripts contact external services. Review the source terms and file sizes before running them.

See [source attribution](ATTRIBUTION.md) for accession numbers, versions and links.
