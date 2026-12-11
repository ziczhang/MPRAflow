.. Modified in the ziczhang/MPRAflow maintenance fork.

.. _Count:

=====================
Count
=====================

.. image:: Count_util.png

Input files
===============

Experiment File
---------------
One CSV row specifies each condition and replicate. The DNA and RNA forward, reverse and UMI columns name FASTQ files relative to --dir. Condition and replicate are single directory names. With --no-umi the UMI columns may be omitted.


.. code-block:: text

    Condition,Replicate,DNA_BC_F,DNA_UMI,DNA_BC_R,RNA_BC_F,RNA_UMI,RNA_BC_R
    Condidtion1,1,C1R1_DNA_barcode_F.fastq.gz,C1R1_DNA_barcode_UMI.fastq.gz,C1R1_DNA_barcode_R.fastq.gz,C1R1_RNA_barcode_F.fastq.gz,C1R1_RNA_barcode_UMI.fastq.gz,C1R1_RNA_barcode_R.fastq.gz
    Condidtion1,2,C1R2_DNA_barcode_F.fastq.gz,C1R2_DNA_barcode_UMI.fastq.gz,C1R2_DNA_barcode_R.fastq.gz,C1R2_RNA_barcode_F.fastq.gz,C1R2_RNA_barcode_UMI.fastq.gz,C1R2_RNA_barcode_R.fastq.gz
    Condidtion1,3,C1R3_DNA_barcode_F.fastq.gz,C1R3_DNA_barcode_UMI.fastq.gz,C1R3_DNA_barcode_R.fastq.gz,C1R3_RNA_barcode_F.fastq.gz,C1R3_RNA_barcode_UMI.fastq.gz,C1R3_RNA_barcode_R.fastq.gz
    Condidtion2,1,C2R1_DNA_barcode_F.fastq.gz,C2R1_DNA_barcode_UMI.fastq.gz,C2R1_DNA_barcode_R.fastq.gz,C2R1_RNA_barcode_F.fastq.gz,C2R1_RNA_barcode_UMI.fastq.gz,C2R1_RNA_barcode_R.fastq.gz
    Condidtion2,2,C2R2_DNA_barcode_F.fastq.gz,C2R2_DNA_barcode_UMI.fastq.gz,C2R2_DNA_barcode_R.fastq.gz,C2R2_RNA_barcode_F.fastq.gz,C2R2_RNA_barcode_UMI.fastq.gz,C2R2_RNA_barcode_R.fastq.gz
    Condidtion2,3,C2R3_DNA_barcode_F.fastq.gz,C2R3_DNA_barcode_UMI.fastq.gz,C2R3_DNA_barcode_R.fastq.gz,C2R3_RNA_barcode_F.fastq.gz,C2R3_RNA_barcode_UMI.fastq.gz,C2R3_RNA_barcode_R.fastq.gz

Design File
-----------
Fasta file of of CRS sequences with unique headers describing each tested sequence

Example file:

.. code-block:: text

    >CRS1
    GACGGGAACGTTTGAGCGAGATCGAGGATAGGAGGAGCGGA
    >CRS2
    GGGCTCTCTTATATTAAGGGGGTGTGTGAACGCTCGCGATT
    >CRS3
    GGCGCGCTTTTTCGAAGAAACCCGCCGGAGAATATAAGGGA
    >CRS4
    TTAGACCGCCCTTTACCCCGAGAAAACTCAGCTACACACTC
    
Association Pickle
------------------
Python dictionary of CRS to Barcodes

Label File (Optional)
---------------------
Tab separated file (TSV) of desired labels for each tested sequence

To create a two-column example with literal tabs, run

.. code-block:: bash

    printf '%s\t%s\n' CRS1 Positive_Control CRS2 Negative_Control CRS3 Test CRS4 Positive_Control > labels.tsv


Count.nf
============================
 
Options
---------------

With :code:`--help` or :code:`--h` you can see the help message.

**Mandatory arguments:**
  --dir                         Directory containing the demultiplexed FASTQ files
  --e, --experiment-file        Experiment csv file

**Required for CRE activity and MPRAnalyze tables:**
  --design                      FASTA of ordered insert sequences.
  --association                 Filtered barcode dictionary from the association workflow.
 
**Optional:**
  --labels                      tsv with the oligo pool fasta and a group label (ex: positive_control), a single label will be applied if a file is not specified
  --outdir                      The output directory where the results will be saved (default outs)
  --bc-length                   Barcode length (default 15)
  --umi-length                  UMI length (default 10)
  --no-umi                      Use this flag if no UMI is present in the experiment (default with UMI)
  --merge_intersect             Require each barcode in both DNA and RNA within a replicate for CRE and MPRAnalyze tables (TRUE/FALSE, default: FALSE)
  --min-dna-counts              Minimum DNA molecules per barcode (default 0)
  --min-rna-counts              Minimum RNA molecules per barcode (default 0)
  --mpranalyze                  Generate MPRAnalyze tables in addition to per-barcode counts
  --thresh                      minimum number of observed barcodes to retain insert (default 10)

Processes
-------------

The count workflow selects the following Nextflow processes according to the options.

raw_counts
  Reads the forward and reverse barcode FASTQs and optional UMI FASTQ in lockstep.
  Counts, order and instrument read identifiers must agree. Terminal /1, /2 or /3
  mate suffixes are permitted. The reverse barcode read is reverse-complemented.

  For trimmed reads contained within the barcode, the known barcode length fixes
  the overlap at forward length + reverse length − barcode length. Two full-length
  reads are compared end to end. Partial coverage uses the same fixed coordinates,
  including when the mates have different lengths. At least one shared base is
  required. The association fastq-join overlap and mismatch options apply only to
  insert sequencing.

  Matching bases are retained. For disagreements, the existing Phred+33 merge
  model must give a quality-weighted identity greater than 0.90 over the overlap.
  A called base resolves an opposing N in an accepted overlap. Conflicting
  called bases use the existing quality-based consensus, which emits N on a tie.
  A pair with a read longer than the barcode uses the legacy overlap search
  with both actual read lengths. All merged barcodes must pass the final length
  and N filters.

  Barcode and retained UMI observations are sorted by sequence. With UMIs, the
  first --umi-length bases define each molecule together with its barcode. Short
  UMIs and retained sequences containing N are excluded. Distinct passing UMIs
  count once per barcode and sample, including one-base UMI variants. Without
  UMIs, each passing read contributes one count.

dna_rna_merge_counts or dna_rna_mpranalyze_merge
  Merge RNA/DNA count matrices per barcode

final_merge (MPRAnalyze option only)
  Merge all DNA/RNA counts into one file
  
final_label (MPRAnalyze option only)
  Label the barcodes 
  
generate_mpranalyze_inputs (MPRAnalyze option only)
  Generate inputs for MPRAnalyze, counts tables and annotation tables for rna/dna 
  
dna_rna_merge
  Merge each DNA and RNA file label with sequence and insert and normalize
  
summarize_replicates
  Combine eligible replicate rows, summarize each CRE and calculate pairwise correlations.

  
Output
==========

The output can be found in the folder defined by the option :code:`--outdir`. It is structured in folders of the condition as

Files
-------------

File tree

.. code-block:: text

    outdir
      |-Condition
        |-allreps.tsv
        |-average_allreps.tsv
        |-average_per_cre.tsv
        |-HepG2_1_2_correlation.txt
        |-HepG2_1_2_DNA_pairwise.png
        |-HepG2_1_2_Ratio_pairwise.png
        |-HepG2_1_2_RNA_pairwise.png
        |-HepG2_all_barcodesPerInsert_box.png
        |-HepG2_barcodesPerInsert.png
            |-Reps
                |-HepG2_1_counts.tsv
                |-HepG2_1_counts.tsv.gz
                |-HepG2_1_DNA_counts.tsv
                |-HepG2_1_DNA_raw_counts.tsv.gz  
                |-HepG2_1_RNA_filtered_counts.tsv.gz
                |-HepG2_1_DNA_filtered_counts.tsv.gz
                |-HepG2_1_RNA_counts.tsv
                |-HepG2_1_RNA_raw_counts.tsv.gz

Files for each Condition
------------------------
allreps.tsv
  Normalized DNA and RNA counts, ratio, log2 ratio and observed barcode count for each row meeting :code:`n_obs_bc >= --thresh` in its own replicate. A CRE can qualify in any subset of replicates.
average_allreps.tsv
  Condition-wide mean ratio, logarithm of that mean ratio and mean observed barcode count.
average_per_cre.tsv
  Number of eligible replicates and mean activity for each insert, as defined below.
HepG2_1_2_correlation.txt
  correlation values for a condition and 2 replicates (ie: HepG2 replicate 1 vs replicate 2)
HepG2_1_2_DNA_pairwise.png
  Correlation plot of DNA counts condition vs two reps (ie: HepG2 replicate 1 vs replicate 2)
HepG2_1_2_Ratio_pairwise.png
  Correlation plot of normalized log2(RNA/DNA) condition vs two reps (ie: HepG2 replicate 1 vs replicate 2)
HepG2_1_2_RNA_pairwise.png
  Correlation plot of RNA counts condition vs two reps (ie: HepG2 replicate 1 vs replicate 2)
HepG2_all_barcodesPerInsert_box.png
  Per-insert median, quartiles and range of replicate log2 activity, colored by the label file.
HepG2_barcodesPerInsert.png
  Histogram of number of barcodes detected per CRS
HepG2_group_barcodesPerInsert_box.png
  Boxplot of CRS normalized per insert, grouped by labels

Files for each replicate in each condidtion
-------------------------------------------
HepG2_1_counts.tsv  
  Per-insert normalized DNA and RNA, their ratio (RNA/DNA), log2 ratio and observed barcode count for this replicate.
HepG2_1_counts.tsv.gz
  table of barcodes with DNA counts and RNA counts
HepG2_1_DNA_consensus_qc.tsv, HepG2_1_RNA_consensus_qc.tsv
  Read totals, merge categories (full, partial, legacy and rejection reasons),
  post-merge filter reasons, valid reads and final counted molecules. Reconciliation
  uses one status per read in each stage. In no-UMI mode counted molecules equals
  valid reads.
HepG2_1_DNA_counts.tsv              
  table of barcodes with DNA counts
HepG2_1_DNA_raw_counts.tsv.gz  
  table of barcodes, UMI, and DNA counts raw
HepG2_1_DNA_filtered_counts.tsv.gz  
  per-barcode and UMI read multiplicities after length and N filters
HepG2_1_RNA_counts.tsv
  table of barcodes with RNA counts
HepG2_1_RNA_raw_counts.tsv.gz
  table of barcodes, UMI, and RNA counts raw
HepG2_1_RNA_filtered_counts.tsv.gz
  per-barcode and UMI read multiplicities after length and N filters


Normalization and replicate summaries
-------------------------------------

The count workflow retains each distinct (barcode, UMI) pair once per sample.
The no-UMI option counts reads. Positive minimum counts use inclusive comparisons
on both fractions after deduplication. An absent fraction contributes zero during
filtering. The barcode TSV ending in .tsv.gz reports the intersection. CRE and
MPRAnalyze tables use the union unless --merge_intersect is enabled. MPRAnalyze
applies this selection within each replicate before combining replicates.
A barcode retained in one replicate may be absent from another. Both counts
for an excluded barcode–replicate pair appear as NA in the final matrices.

For each fraction, let S be the summed counts for an insert, n its number of
retained barcodes and T the total count of all retained barcodes in that
replicate and fraction. The legacy columns dna_count and rna_count are
(S + 1) / (n + 1) / T times one million. T includes unassigned and ambiguous
barcodes under no_BC. The count workflow applies no outlier filter. The
pseudocount is added once per insert. Activity is log2 of normalized RNA
divided by normalized DNA. A zero library total raises an error.

allreps.tsv uses the inclusive --thresh minimum on observed barcodes.
Older runs that used make_master_tables.R could compare the threshold as text.
With a cutoff of 5, an insert with 123 observed barcodes could be dropped.
The Python summary can rebuild these files from the saved per-replicate CRE
tables. For example, run the following in a new output directory, using the
threshold from the original analysis and one --counts argument per replicate.

.. code-block:: bash

    conda run -n MPRAflow python /path/to/MPRAflow/src/summarize_replicates.py \
        --condition HepG2 --thresh 5 \
        --counts 1 /path/to/HepG2_1_counts.tsv --counts 2 /path/to/HepG2_2_counts.tsv

average_allreps.tsv preserves the historical condition-wide summary including
the eligible no_BC row. Its mean_log2 is the logarithm of the mean ratio.
average_per_cre.tsv reports n_replicates, mean_replicate_log2, mean_ratio,
mean_n_obs_bc and log2_mean_ratio per eligible insert. Replicates contribute
equally. Pooling molecules across replicates requires separate raw totals.
Pairwise correlations use shared eligible inserts and exclude no_BC; Pearson
uses log2 values and Spearman uses ranks. NormSymmetry sums the absolute
difference in the number of positive and negative paired differences over the
DNA, RNA and ratio endpoints.

Labels annotate the figures. Eligible inserts without a label remain in the correlations under NA.
The older R summary used an inner label join that could remove eligible inserts with partial annotations.
