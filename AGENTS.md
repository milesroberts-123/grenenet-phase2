# GrENE-net phase 2 — Agent notes

Research repo for population-genetics simulations and pool-seq analyses. Primary languages: Snakemake, R, Python, SLiM.

## Entry points

- **Snakemake pipeline**: `workflow/Snakefile` is the main entry point.
  - `all_gt_sims` — SLiM genetic-drift simulations (`results/slim/{ID}_neutfreqs.tsv`).
  - `all_poolseq` — fastp + freqk empirical allele-frequency calls (`freqk_call_results/{sample}.txt`).
- **R analysis**: `resources/03_linked_selection.Rmd` is the current primary notebook.
- **Parameter generation**: `resources/06_sim_parameters.R` regenerates `config/gt_params.tsv`.
  (The historical-vs-modern Fst simulations and their parameter generation moved to the
  `fst-time-series-simulations` repository.)

## Running the pipeline

Run from inside `workflow/`, e.g.:

```bash
cd workflow
snakemake --profile profiles/default all_gt_sims --dry-run
snakemake --profile profiles/local all_gt_sims
```

Profiles:

- `profiles/default` — Slurm on Savio (account `co_moilab`, partition `savio3_htc`, QOS `savio_lowprio`).
- `profiles/local` — local execution, 20 jobs.
- `profiles/msu` — MSU Slurm profile (account `josephsnodes`).

The Snakefile pins `min_version("9.5.1")` and loads `config/config.yaml` from `../config/config.yaml`.

## R workflow conventions

- R source modules live in `resources/R/` (`gt.R`, `misc.R`, `plot.R`).
- Modules are loaded with `box::use()`, e.g. `box::use(./R/gt[...])`.
- Tests are in `resources/R/tests.R` and run via `testthat::test_file("./R/tests.R")` from within the Rmd.
- The main notebook writes outputs to `results/by-date/<YYYY-MM-DD>/` using `Sys.Date()` in the path.
- Publication figures use the `pub_theme` / `save_fig()` helpers in the setup chunk of `resources/03_linked_selection.Rmd` (copied from the lepto project): Science Advances canvas widths 90/144/184 mm (max recommended depth 199 mm), 9 pt bold panel letters, no figure titles, cairo PDF plus 600 dpi PNG at final physical size, and a `figure_manifest.tsv` entry. New figure chunks must export through `save_fig()`.
- Use the `plot:` commit prefix for commits that update figure plotting.
- Before reporting any rendered figure, open and inspect the actual image at final size. Iterate until label crowding, clipping, legends/colour placement, and title/axis placement are clean; do not hand off an unchecked render.
- Use Greek symbols in figure labels instead of spelling them out (e.g. `ρ` rather than `rho`); use plotmath expressions when the PDF device needs them.

## Important gotchas

- **Absolute paths in `config/config.yaml`**: they currently point to Savio-specific paths (`/global/scratch/users/...` and `/global/home/users/...`) and must be updated for a new machine.
- **`config/reads.tsv` also contains absolute FASTQ paths** and is filtered in the Snakefile to samples starting with `S`:

  ```python
  reads = reads[reads['sample'].str.contains('^S')]
  ```

  Only those samples drive `all_poolseq`.
- **`reads.tsv` vs `samples_phase1_poolseq.tsv`**: the latter is a simple sample list; `reads.tsv` actually maps samples to R1/R2 paths.
- **`.gitignore` is aggressive**: it ignores `*.tsv`, `*.csv`, `*.txt`, `*.html`, `*.pdf`, `*.fa`, `*.fasta`, `*.vcf*`, all of `data/`, all of `results/`, and `.snakemake/`. Existing tracked files stay tracked, but new outputs and intermediate files will not show up as untracked.
- **No requirements/lock files**: dependencies come from the Snakemake conda envs in `workflow/envs/` and whatever R packages the notebooks `library()` load.
- **`config/sampling_times.tsv`**: loaded in `workflow/Snakefile` and used by included rules.
- **Simulation parameter tables are generated**: edit `resources/06_sim_parameters.R` if you need to change the design, then rerun it to rebuild `config/gt_params.tsv` and `config/fst_params.tsv`.
- **Do not set memory resources in `profiles/default`**: Savio (UC Berkeley) restricts memory requests on `savio3_htc`/`savio_lowprio`. Memory resources belong in `profiles/msu` (e.g. `mem_mb_per_cpu`) or `profiles/local` only.
- **Legacy rules** are commented out in the Snakefile under `rules/legacy/`; they are not part of the current pipeline.
- **Two simulation families** in `slim.smk`, selected by the `type` column: `wf` runs `gt_expectations.slim`; any other value (currently `nonwf`) routes to the seed-bank script. Within a family, `USE_VCF` picks the source of variation: `0` simulates a fresh genome and burns in de novo mutations, `1` seeds the run from standing variation read out of a VCF. Scripts: `gt_expectations.slim` (wf, USE_VCF=0), `gt_expectations_structured.slim` (wf, USE_VCF=1), `gt_expectations_seed_bank.slim` (bank). The wf VCF path is not yet runnable: `gt_expectations_structured.slim` still takes `-d tmu`/`-d alpha` and hardcodes 231 founders and 10 generations, so that shell branch exits with an error rather than running.

## Notebook validation without cluster data

- Validate `03_linked_selection.Rmd` edits locally: extract the target chunk
  by fence markers and `knitr::purl()` + `parse()` the whole document;
  run the chunk verbatim in R on small synthetic stubs (`gen0` with
  `chrom`/`pos`/`class`/`X0_0_0`, `hapfire` as a small single-CSV Arrow
  dataset of `site_gen_plot` columns written with `fwrite` on integer `pos`,
  since `write.csv` renders large integers in scientific notation).
- Mirror the notebook cwd layout when a chunk `ggsave`s to
  `../results/by-date/`: run inside `<tmp>/<repo>/` with
  `<tmp>/results/by-date/<today>/` as its sibling.
- Never trust in-scan `slice_head` + `slice_tail` or row-number filters on
  Arrow datasets — `collect()` the needed columns once, then `slice()`
  locally in R (see the Arrow ordering hazards in project memory).

## OpenCode session transcript archive

- Before every push: export the full OpenCode transcript as raw JSON
  (`opencode export <session-id>`), compress it with `xz -9` to
  `session-<short-id>.json.xz` at the repo root, commit, then push
  (the archive commit can share the push command line).
