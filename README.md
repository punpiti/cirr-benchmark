# CIRR / CIRR-Hybrid benchmark for low-depth mitochondrial reference refinement

Code, inputs and per-job records for the article *Conservative Iterative Reference Refinement with Anchored Local Assembly for Low-Depth Mitochondrial Sequencing* (Nalina Phisanbut, Poonsak Nuchsiri, Benchapol Benchaphattharaworakul and Punpiti Piamsa-nga; Department of Computer Engineering, Faculty of Engineering, Kasetsart University).

The CIRR software for general use is released separately as `cirr-refine` (MIT licence; https://github.com/punpiti/cirr, DOI [10.5281/zenodo.25508147](https://doi.org/10.5281/zenodo.25508147)). This archive contains the research implementation that produced the reported results, the scripts that ran and summarised each experiment, and the per-job records behind the article's tables, figures and supplementary files. ASEM and ASEM_Hybrid are the internal names of CIRR and CIRR-Hybrid in the code and some records.

This archive: version 1.0.0, DOI [10.5281/zenodo.25508144](https://doi.org/10.5281/zenodo.25508144); source repository https://github.com/punpiti/cirr-benchmark.

## Quick checks (Python 3 standard library only; no benchmark job is executed)

```
python3 verify_archive.py      # SHA-256 of every file
python3 reproduce_summaries.py # ~5 s
```

`reproduce_summaries.py` recomputes, from the per-job records, the eleven-method main-benchmark summary (229,680 jobs; S1 Table) after checking every recorded F1 against F1 = 2C/(2C+W+U) from the recorded correct (C), incorrect (W) and missing (U) base counts, and the seven-method NA07000 comparison (336 jobs; Table 2 and S3 Table). Example: CIRR-Hybrid, 20,880/20,880 scoreable outputs, mean identity 92.41% and F1 0.9666.

## Layout

| Path | Content |
|---|---|
| `implementation/forward-only/` | Research implementation used for the main benchmark (forward-strand reads): `scripts/` (CIRR placement and consensus, CIRR-Hybrid, SRSC, wrappers for Pilon, MIA, NOVOPlasty and GetOrganelle, read simulation and scoring), `package/` (installable core), `analysis/` (grid, NA07000, read-length and timing runners, scoring with ambiguous bases), `data/` (reference genomes) |
| `implementation/strand-aware/` | The same implementation with strand-aware read placement, used for the mixed-orientation and NA07000 analyses; includes the NA07000 truth sequence and `scripts/extract_real_wgs_reads.sh` |
| `analysis/` | Runners, acceptance checks and summaries of the later experiments: eleven-method grid (`full_grid`, `comparators`, `nucleoveq_hybrid`, `mitobim_grid`), admission and evidence controls (`nucleoveq_mechanism`), sequencing-error and parameter controls (`robustness_controls`, `controls`, `targeted_followup`), orientation, NA07000, read length and timing |
| `records/` | Per-job records and summaries as CSV (see below) |
| `data/` | Species taxonomy used for the divergence tiers, and the NA07000 input description |

## Records

| Folder | Content | Article |
|---|---|---|
| `main_grid/` | 30 mammals, 870 ordered pairs, depths 1-8X, 3 replicates: ten methods (208,800 jobs) and Trinity + Nucleoveq (20,880 jobs), with tier/depth, paired, species-deletion, zero-for-failure and composition summaries | Results; Figures 3-4; S1 Table |
| `assembly_admission_factorial/` | Assembly enabled/disabled x read-admission threshold at 1X/4X/8X on the full panel; default-control agreement; contig-evidence replay on twelve pairs | Table 1; S2 Table |
| `admission_1x/` | 1X read-admission diagnostics | S2 Table |
| `error_and_settings/` | Sequencing-error profile, Hybrid settings, external matched controls and targeted threshold/k-mer contrasts on twelve cross-tier pairs | S3 Table |
| `orientation/` | Strand-aware versus forward-only outputs, full panel and twelve pairs | Results; S3 Table |
| `higher_depth/` | Twelve pairs at 15X/30X | S3 Table |
| `read_length/` | Three named pairs, read-length conditions | S3 Table |
| `na07000/` | Seven methods on NA07000 reads with chimpanzee and *Varecia* starting references (336 jobs), orientation and additional CIRR/CIRR-Hybrid controls, starting-reference scores | Table 2; S3 Table |

Values are copied exactly as stored in the original records. Accuracy is blank where a job returned no scoreable output; output counts are reported separately. Boolean cells are 1/0. Large job tables are gzip-compressed. Timing records for Table 3 and the terminal-gap check are in the article's S1 Data.

## Inputs

* Mitochondrial genomes (NCBI GenBank/RefSeq) are bundled as FASTA under `implementation/*/data/`; accessions are in the file names and in S1 Text.
* Simulated reads are regenerated deterministically from these genomes (`common.simulate_shotgun_reads` with `stable_seed`); every job record carries the SHA-256 of its read set.
* NA07000 reads (ENA run ERR3239279) are not redistributed. `data/na07000_input.json` gives the retrieval script and the expected SHA-256 of the extracted BAM.

## Re-running jobs

`implementation/forward-only/analysis/panel30_grid/run_panel30_grid.py` runs the main-grid methods; set `PANEL30_RESULTS_DIR` for the output folder. Each job record includes the SHA-256 of the output sequence (`theta_sha256`), so any re-run job can be compared directly; we confirmed exact output identity for CIRR and CIRR-Hybrid jobs from this archive. External tools (Pilon, MIA, NOVOPlasty, GetOrganelle, MITObim, ARC, Trinity 2.4.0 and the upstream Nucleoveq MATLAB code, which is not redistributed) must be installed separately. Scripts under `analysis/` were written for the authors' distributed runs; their default work-root paths (`/home/benchmark/...`) and node names must be adapted before use.

## Licence

Code and documentation: MIT (`LICENSE`). Bundled sequence data come from NCBI GenBank/RefSeq and the 1000 Genomes Project and remain subject to their providers' terms.
