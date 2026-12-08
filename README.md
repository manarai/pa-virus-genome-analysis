# PA-virus genome: PHAROKKA annotation and reproducibility

This repository preserves the provisional PA-virus sequence supplied in a Word document, the unmodified output of an actual PHAROKKA run, analysis scripts, logs, checksums, and a pinned software environment. **This is an automated annotation of a supplied genome, not a de novo reconstruction from raw sequencing reads.** The sequence, results and source document may be unpublished; keep the repository private until the research team authorizes disclosure.

## Audit summary

The Word sequence and FASTA match exactly at all **71,984 bases**. The original run completed with PHAROKKA 1.10.1 and PHANOTATE 1.6.7; its outputs contain **99 predicted CDSs**, 73 in the unknown-function category. The raw log and GFF, feature table, merged TSV, FASTA, and analysis CSV support these counts. A complete repeat using the same installed software and database also produced 99 CDSs; all 11 selected output files compared were byte-identical to the original. We found no evidence that the reported computational results were fabricated. This is an integrity and same-software reproducibility assessment, **not proof that the genome is complete or that the predicted functions are biologically correct**.

The closest reported Mash sketch match was Pseudomonas phage L15 (OQ992559), distance 0.00997914, 682/1000 matching hashes. A Mash distance is not percent nucleotide identity or proof of host, species or novelty. The run's CARD and VFDB hit tables contain no hits at the applied thresholds; independently, PHROG labels `PAVTMP_CDS_0063` a **toxin candidate**. This is not experimental confirmation or evidence of safety.

Before submission, inspect the sequence joins and boundaries with the originating traces/reads, and curate predictions. `PAVTMP_CDS_0001` lacks a stop codon and is not marked partial in the generated feature table. Eight predicted CDSs have alternative GTG or TTG starts for which the emitted first amino acid may need curator attention if the codon is a genuine initiator. The generated GenBank-format file records topology `linear`, but topology has not been established. `PA_virus_provisional` and `PAVTMP` are temporary internal labels, not GenBank accession numbers. **Do not submit the uncurated output as a verified complete genome.** See [the detailed audit](docs/verification_audit.md).

## Repository contents

| Path | Contents |
| --- | --- |
| `data/` | Original Word file, exact input FASTA, extraction metadata |
| `results/` | Unmodified PHAROKKA output, annotations, sketches/hits, and per-tool logs |
| `results_L15/` | Unmodified PHAROKKA output from an independent run on the public L15 reference |
| `replay_results/` | Full unmodified output of the same-software repeat run |
| `analysis/` | Derived spreadsheet-readable CDS summary and automated quality flags |
| `workflow/` | Portable source extraction, database preparation, full annotation, summary, comparison and integrity scripts |
| `environment/` | Linux ARM64 explicit locked package artifacts and installed package metadata |
| `provenance/` | Original successful and failed-at-startup run logs, commands, checksums and historical scripts |
| `docs/` | Audit and original historical assessment/reports |
| `tests/` | Input-extraction tests and annotation-wrapper safety/argument tests using stub tools |

Historical scripts, reports and logs intentionally preserve the paths and assumptions of the sandbox in which they were produced. In particular, `docs/original_assessment.md` predates the run, so its statement that PHAROKKA had not yet been run is historical, not the current status. Those paths are not portable instructions; use `workflow/` below. Original raw outputs are kept unchanged; no biological curation has been applied.

## Preliminary two-panel figure

`figures/PAvirus_preliminary_genome.png` shows the predicted gene map and GC content, and a local BLASTN comparison to [Pseudomonas phage L15, OQ992559.1](https://www.ncbi.nlm.nih.gov/nuccore/OQ992559.1). The figure, vector PDF/SVG, raw HSPs and script are included; see [figure methods and caption](docs/preliminary_figure_methods.md) and [alignment methods](docs/l15_alignment_methods.md). The two BLASTN HSPs have 98.637% and 97.365% identity individually; their arrangement suggests an apparent coordinate-origin offset but does not demonstrate circularity, physical topology or genome completeness. The HSP ribbons are endpoint spans, not base-by-base alignments or genome-wide ANI. Word-highlighted intervals are not unresolved N gaps.

To recreate the figure in a separate Python environment, without changing the PHAROKKA environment:

```bash
python3 -m venv work/figure-venv
work/figure-venv/bin/python -m pip install -r environment/figure_requirements.txt
work/figure-venv/bin/python workflow/plot_pa_virus_figure.py
```

The plot was initially generated with Python 3.13.18, Matplotlib 3.11.2, Biopython 1.88 and DNA Features Viewer 3.1.5. The three principal libraries are pinned, while their transitive dependencies are not fully locked. The script overwrites its figure outputs, validates input identifiers, sequence hash and feature coordinates, and accepts alternative input and output paths via `--help`.

### Circular-style coordinate view

`figures/PAvirus_preliminary_circular.png` is an alternative display of the same sequence and predictions, with an explicit break between its supplied ends. **It does not establish circularity or an end-to-end connection.** From the same plotting environment, run `work/figure-venv/bin/python workflow/plot_pa_virus_circular.py` to regenerate the PNG, SVG, PDF, and metadata JSON. See [circular figure methods and caption](docs/preliminary_circular_figure.md) for track interpretation and coordinate conventions.

`figures/L15_preliminary_circular.png` is the matching view of reference L15 (OQ992559.1), using its own new PHAROKKA predictions: 99 CDSs versus 89 CDS annotations in the original GenBank record. The source record is labeled linear; the open circular-style display does not establish topology. Run `work/figure-venv/bin/python workflow/plot_l15_circular.py` to regenerate it. See [L15 figure methods and run details](docs/l15_circular_figure.md).

## Reproduce on Linux ARM64

The locked environment is **Linux aarch64/ARM64 only**. Install [micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html) and ensure `micromamba`, Python 3, GNU `tar`, `sha256sum`, and `md5sum` are available. Allow substantial disk space (at least 10 GB recommended for the environment, caches, archive, chunks, extracted database, and outputs) and network access to conda repositories and Zenodo. Versions, upstream file availability, external services, and resources may change. This lock is not portable to x86-64 or macOS; a separately validated environment is required there.

In a shell from the repository root:

```bash
# 1. Verify the archived artifacts and test extraction.
python3 workflow/verify_artifacts.py
python3 -m unittest discover -s tests -v
mkdir -p work
python3 workflow/extract_genome.py data/original_gap_filled_genome.docx \
  --fasta work/extracted.fasta --report work/extraction_metadata.json
cmp data/PA_virus_provisional.fasta work/extracted.fasta

# 2. Create the exact recorded 186-package Linux ARM64 environment.
# Packages must remain available at the pinned URLs; SHA-256 fragments are recorded.
micromamba create -y -p "$PWD/work/env" -f environment/linux-aarch64-explicit.txt

# 3. Download, verify and extract the PHAROKKA v1.8.0 database.
# The archive is about 656 MB; this step resumes chunks if interrupted and
# refuses to overwrite an already-extracted database.
bash workflow/prepare_database.sh work/database

# 4. Repeat the original default single-phage annotation. The wrapper refuses
# to overwrite an existing output folder; use a new name for each run.
micromamba run -p "$PWD/work/env" bash workflow/run_pharokka.sh \
  work/extracted.fasta work/database/pharokka_v1.8.0_databases work/replay

# 5. Recreate the convenience CDS summary and QC, and compare to the baseline.
micromamba run -p "$PWD/work/env" python workflow/summarize_results.py \
  --input work/extracted.fasta --results work/replay \
  --extraction-report work/extraction_metadata.json --output-dir work/replay_analysis
micromamba run -p "$PWD/work/env" python workflow/compare_runs.py \
  --baseline results --replicate work/replay --report work/replay_comparison.json
```

The original successful command used four threads, `-p PAvirus -l PAVTMP`, the default single-phage PHANOTATE/PHROG MMseqs2/PyHMMER mode, CARD/VFDB and Mash; it used `-f` solely to replace an output folder left by an initial failed dependency check. The wrapper intentionally refuses to overwrite existing directories instead. No `--fast` or reorientation was used. An initial run failed before annotation with MMseqs2 20; after pinning MMseqs2 18.8cc5c the reported run succeeded. See `provenance/run_metadata.txt` and both logs.

The database archive is from [Zenodo record 17110353](https://zenodo.org/records/17110353), MD5 `a63c485241b900a11989bd1821bfbb09`, SHA-256 `d3c1de69c3ee00583fd8c2a3292766d61175403daad4e254376984a5c579df3f`; the recorded INPHARED sketch date was August 9, 2025. The archive is **not** included in this repository. File-level database hashes are in `provenance/database_files_sha256.tsv`. The setup script uses the archived checksums, rejects a mismatched download, and extracts only after successful verification.

The explicit environment was recreated offline from a locally populated package cache. Two attempts to recreate it with an initially empty isolated cache timed out in this sandbox after 5 and 3 minutes, respectively; the logs are retained in `provenance/environment_online_recreation_log.txt` and `provenance/environment_online_retry_log.txt`. A further attempted ranged recovery finished and verified one of two interrupted large packages but also timed out before completing the other; see `provenance/resume_conda_test.log`. A fresh-network installation was therefore **not verified**. The archive verification/extraction path was tested with the already downloaded archive, and all 34 recorded database-file hashes matched. The new database downloader successfully resumed one partially downloaded chunk from Zenodo, reassembled it with cached chunks, and verified the complete archive; a fully fresh download of all database chunks was not independently tested. The recorded CSV and quality-check JSON were regenerated byte-for-byte in the reconstructed environment. Repeats compare sequence, CDS locations/products/translations, selected merged-TSV fields, and selected file hashes; paths, timestamps and logs may differ. Identical predictions on the same input and software demonstrate computational repeatability only, not independent biological validation.

## Integrity and source data

`provenance/artifact_sha256.tsv` lists SHA-256 hashes of repository files other than itself. The standard-library checker validates those hashes and cross-file counts and coordinates. The original input DOCX hash is `02c28bdf3284fac029a8644edb7c95551d73db706d8784835a644d9af4790340`; the SHA-256 of the uppercase unwrapped sequence is `140b7a34a40d53ff81ac90afd81acea74f1053fdb5db36538160511e7a146fe4`.

No license for the user-supplied sequence or this repository is asserted here. PHAROKKA and external databases are subject to their respective upstream terms. Confirm ownership, authorship, metadata and publication permissions with the research team before external disclosure.
