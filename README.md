<!-- Modified in the ziczhang/MPRAflow maintenance fork. -->
# MPRAflow (maintenance fork)

This fork maintains MPRAflow after upstream development ended. OpenAI Codex contributed most of the code for the fixes and modernization in this fork. [Original paper (Gordon et al., *Nature Protocols*, 2020)](https://doi.org/10.1038/s41596-020-0333-5) · [Original developers](docs/authors.rst) · [Upstream README](https://github.com/shendurelab/MPRAflow#mpraflow)

## What changed

- **Runtime.** All four workflows use Nextflow DSL2 and share one Conda environment with Python 3.12. Local runs use a private work directory (normally under `/tmp`), clean it after results are copied, and retain task files on failure.
- **Association.** The default `exact` mode matches the entire insert in the design’s forward orientation (`--exact-strand reverse` for the opposite strand). Use `--aligner global --max-edits 1` to allow one substituted, inserted or deleted base. Ties between CREs remain unassigned. Both modes save per-read decisions. BWA-MEM (`--aligner mem`) saves an indexed BAM. The former `aln` mode was removed. [Association guide](docs/association.rst)
- **Count.** Barcode merging handles unequal mate lengths. The observed-barcode threshold is applied numerically within each replicate, and `--merge_intersect true` also applies to MPRAnalyze matrices. [Count guide](docs/count.rst)
- **Saturation mutagenesis.** The combined variant-effect model supports different numbers of replicates. [Analysis guide](docs/saturation_mutagenesis.rst) · [Validation results](docs/validation.md)

## 1. Install once

Run all commands from the root of this fork on Linux with Conda installed.

```bash
conda env create -f environment.yml
```

## 2. Assign barcodes to CREs

Use the design FASTA and demultiplexed, trimmed FASTQs. Adapt the paths and barcode length (15 bases here) to your library. For single-end inserts, omit `--fastq-insertPE`.

```bash
conda run -n MPRAflow nextflow run association.nf \
  --name library --design design.fa \
  --fastq-insert association/insert_fwd.fastq.gz \
  --fastq-insertPE association/insert_rev.fastq.gz \
  --fastq-bc association/barcode.fastq.gz \
  --bc-length 15 --outdir outs/association
```

Check `outs/association/library/library_association_qc.tsv` for merge success and accepted barcode observations. Count uses the dictionary and FASTA from that directory.

## 3. Count DNA and RNA and read the activity tables

Create `experiment.csv` with one row per condition and replicate. FASTQ names are relative to `--dir` (`counts/` below). The example uses 10-base UMIs. For libraries without UMIs, omit the UMI columns and replace `--umi-length 10` with `--no-umi`.

```csv
Condition,Replicate,DNA_BC_F,DNA_UMI,DNA_BC_R,RNA_BC_F,RNA_UMI,RNA_BC_R
cells,1,dna_f.fastq.gz,dna_umi.fastq.gz,dna_r.fastq.gz,rna_f.fastq.gz,rna_umi.fastq.gz,rna_r.fastq.gz
```

```bash
assoc=outs/association/library
conda run -n MPRAflow nextflow run count.nf \
  --dir counts --e experiment.csv --bc-length 15 --umi-length 10 \
  --design "$assoc/design_rmIllegalChars.fa" \
  --association "$assoc/library_filtered_coords_to_barcodes.pickle" \
  --outdir outs/count
```

In `outs/count/cells/`, **`allreps.tsv`** reports activity for each CRE that meets `--thresh` in that replicate (default 10 observed barcodes). **`average_per_cre.tsv`** gives one row per qualifying CRE, including its mean replicate log2 activity and the number of contributing replicates.

Association runs in parallel by insert-read chunk and count by condition, replicate and DNA/RNA fraction. Add `-executor.cpus 8` to either run for eight local CPU slots. By default Nextflow uses the logical CPUs visible to it. On a cluster, use `-w` to select a shared work directory that persists after the run. [Cluster setup](docs/cluster.rst)
