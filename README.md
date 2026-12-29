# ARG-Sniper

ARG-Sniper is a Nextflow DSL2 pipeline for detecting antimicrobial resistance
(AMR) genes in paired-end sequencing reads. It runs one or more of GROOT, ARIBA,
KARGA, SRST2, and ARGprofiler/KMA in parallel and combines supported tool outputs
into a per-sample summary.

> ARG-Sniper reports gene-level matches. It does not call SNP-based resistance
> mechanisms.

## Pipeline overview

For each sample, the pipeline:

1. Discovers paired FASTQ files using `fromFilePairs`.
2. Runs the enabled tools independently:
   - GROOT align/report
   - ARIBA run and summary
   - KARGA
   - SRST2
   - KMA alignment followed by MAPSTAT filtering
3. Collects tool reports for the sample.
4. Generates `summary_<sample>.tsv`.

The canonical entry point is [main.nf](main.nf). The `qib` profile is configured
for Singularity and Slurm.

## Requirements

- Nextflow 22.04 or later
- Singularity
- A Slurm cluster for the `qib` profile
- Prepared databases and container images listed in `nextflow.config`
- Python 3 with Pandas for the summary process

The pipeline is not limited to the bundled QIB paths in the configuration;
database and container paths can be overridden with command-line parameters or
a parameters file.

## Input

The default read pattern is:

```text
reads/*_R{1,2}.fastq.gz
```

File pairs must share a sample prefix, for example:

```text
sample1_R1.fastq.gz
sample1_R2.fastq.gz
```

Use `--reads` to override the pattern:

```bash
--reads '/path/to/reads/*_R{1,2}.fastq.gz'
```

## Databases

The pipeline expects these database inputs:

| Parameter | Expected input |
|---|---|
| `grootdb` | GROOT index directory |
| `aribadb` | Prepared ARIBA database directory |
| `kargadb` | KARGA database FASTA |
| `srst2db` | SRST2 gene database FASTA |
| `argprofilerdb` | ARGprofiler KMA index name/prefix passed to `kma -t_db` |
| `argprofilerdb_refdata` | Reference name/length table for the same KMA index |
| `metadata_file` | panARG annotation TSV |

Database paths are validated for enabled tools before processes are submitted.

## Configuration

The default values are in [nextflow.config](nextflow.config). Important
parameters include:

| Parameter | Purpose | Default |
|---|---|---|
| `reads` | Paired FASTQ glob | `reads/*_R{1,2}.fastq.gz` |
| `output` | Published result directory | `./results` |
| `work_dir` | Nextflow work directory | `./work` |
| `groot_cov` | GROOT coverage threshold | `0.95` |
| `kma_mrs` | KMA minimum relative score | `0.75` |
| `mapstat_filter_args` | MAPSTAT filtering thresholds | configured in `nextflow.config` |
| `NCPUS` | Default CPU allocation | `16` |
| `MEM` | Default memory allocation | `128 GB` |

Tool-specific CPU, memory, and SRST2 wall-time settings are also defined in
`nextflow.config`. The initial SRST2 allocation is:

```text
16 CPUs, 128 GB memory, 72 h wall time
```

Confirm that `72 h` is permitted by the selected Slurm partition.

## Run locally or on a cluster

Show the built-in help:

```bash
nextflow run main.nf --help
```

Run with command-line overrides:

```bash
nextflow run main.nf \
  -profile qib \
  --reads '/path/to/reads/*_R{1,2}.fastq.gz' \
  --output '/path/to/results' \
  --grootdb '/path/to/groot/index' \
  --aribadb '/path/to/ariba/prepare' \
  --kargadb '/path/to/karga/sequence.fa' \
  --srst2db '/path/to/srst2/sequence.fa' \
  --argprofilerdb '/path/to/argprofiler-index' \
  --argprofilerdb_refdata '/path/to/argprofiler.refdata' \
  --metadata_file '/path/to/panARG_annotations.tsv'
```

When using the QIB profile, submit through Nextflow's Slurm executor:

```bash
nextflow run main.nf -profile qib
```

The controller job and tool tasks have separate resource requests. The
`job_submission.sh` script starts the Nextflow controller; tool processes are
submitted by Nextflow to the queues configured in `nextflow.config`.

## Run from a parameters file

Create `parameters.json`:

```json
{
  "reads": "/path/to/reads/*_R{1,2}.fastq.gz",
  "output": "/path/to/results",
  "grootdb": "/path/to/groot/index",
  "aribadb": "/path/to/ariba/prepare",
  "kargadb": "/path/to/karga/sequence.fa",
  "srst2db": "/path/to/srst2/sequence.fa",
  "argprofilerdb": "/path/to/argprofiler-index",
  "argprofilerdb_refdata": "/path/to/argprofiler.refdata",
  "metadata_file": "/path/to/panARG_annotations.tsv",
  "skip_groot": false,
  "skip_ariba": false,
  "skip_karga": false,
  "skip_srst2": false,
  "skip_kma": false
}
```

Run:

```bash
nextflow run main.nf \
  -profile qib \
  -params-file parameters.json
```

Command-line parameters override values loaded from `nextflow.config`; a
parameters file is also a convenient way to keep cluster-specific paths out of
the pipeline source.

## Skip selected tools

```bash
--skip_groot true
--skip_ariba true
--skip_karga true
--skip_srst2 true
--skip_kma true
```

For example:

```bash
nextflow run main.nf -profile qib --skip_srst2 true
```

## Resume and reports

Resume completed tasks:

```bash
nextflow run main.nf -profile qib -resume
```

The QIB configuration can generate:

- `nextflow-benchmark-report.html`
- `nextflow-trace.txt`
- `nextflow-timeline.html`

The report and trace paths are based on `params.output`.

## Output structure

```text
results/
├── groot_results/
│   └── groot_report_<sample>.tsv
├── ariba_results/
│   ├── ariba_report_<sample>.tsv
│   └── ariba_summary_<sample>.csv
├── karga_results/
│   └── karga_report_<sample>.csv
├── srst2_results/
│   └── srst2_report_<sample>_fullgenes_sequence_results.txt
├── argprofiler_results/
│   ├── ARGprofiler_report_<sample>.txt
│   └── kma/
└── summary/
    └── summary_<sample>.tsv
```

## Submit through `job_submission.sh`

Update the absolute pipeline path, log paths, mail settings, and partition in
`job_submission.sh` for your account before submitting.

Set a parameters file if needed:

```bash
PARAMS_FILE=/path/to/parameters.json sbatch job_submission.sh
```

Or submit with defaults:

```bash
sbatch job_submission.sh
```

The script uses `main.nf`, enables the `qib` profile, and requests report,
trace, and timeline outputs.

## Troubleshooting

- **No files found:** verify `--reads` and confirm the `_R1`/`_R2` naming.
- **Database validation failure:** verify that the path exists and is accessible
  from the compute nodes.
- **ARGprofiler database mismatch:** ensure `argprofilerdb_refdata` was generated
  from the same KMA index prefix supplied by `argprofilerdb`. The prefix itself
  is not necessarily a file path, so the pipeline validates the refdata file
  and passes the prefix unchanged to KMA.
- **Slurm time limit:** check the partition limit and adjust `srst2_time`, or
  use a partition that permits the required wall time.
- **Python/Pandas failure:** verify that Python and Pandas are available in the
  summary environment/container used on the cluster.
- **Re-run after changing parameters:** use `-resume` to reuse completed tasks,
  then verify that changed parameter-sensitive tasks are not cached.

## Repository layout

```text
main.nf                 Canonical pipeline entry point
nextflow.config         Parameters, profiles, and resource settings
job_submission.sh       Example Slurm controller submission
modules/                Tool processes
bin/                    Summary and MAPSTAT helper scripts
datasets/               Database build/download utilities
```
