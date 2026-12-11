.. Modified in the ziczhang/MPRAflow maintenance fork.

.. _Association:

=====================
Association
=====================

.. image:: Association_util.png

Input files
===============

Fastq Files
-----------
Supply an insert FASTQ and its barcode FASTQ. Paired-end inserts also have a reverse FASTQ.
Plain and gzip-compressed FASTQs are supported. FASTQ identifiers are the first
whitespace-delimited header field with a terminal ``/1``, ``/2`` or ``/3`` removed.
Each cluster identifier must occur once per FASTQ. Forward and reverse insert reads
must occur in the same order. A reordered barcode FASTQ is joined by identifier on disk.
Missing, extra or duplicate identifiers stop the run.

Design File
-----------
Supply a FASTA entry for each candidate regulatory sequence (CRS).
The first whitespace-delimited field of each FASTA header is the identifier.
Square brackets are converted to underscores in identifiers and in the first column
of the label file. The resulting identifiers must be unique. The identifiers
``*``, ``=`` and ``no_BC`` are reserved. The count workflow uses ``no_BC``
for unassigned barcodes.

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

Label File (Optional)
---------------------
Tab separated file (TSV) of desired labels for each tested sequence

Example file:

.. code-block:: text

    CRS1  Positive_Control
    CRS2  Negative_Control
    CRS3  Test
    CRS4  Positive_Control

.. note:: If you provide a label file, the first column of the label file must exactly match the FASTA file or the files will not merge properly in the pipeline.

.. Variant File (Optional)
    -----------------------
    For libraries of test sequences with single nucleotide variants (SNVs), a TSV of locations and base pair changes in each CRS

.. Example file
    reference_name  variant_positions ref_bases alt_bases
    ref1  130 A T
    ref2  108 G A
    ref3 67,99 A,C C,T

association.nf
============================

Options
---------------

With :code:`--help` or :code:`--h` you can see the help message.

**Mandatory arguments:**
  --fastq-insert                Full path to library association fastq for insert (must be surrounded with quotes)
  --fastq-bc                    Full path to library association fastq for bc (must be surrounded with quotes)
  --design                      Full path to fasta of ordered oligo sequences (must be surrounded with quotes)
  --name                        Name of the association. Files will be named after this.

**Optional:**
  --fastq-insertPE              Full path to library association fastq for read2 if the library is paired end (must be surrounded with quotes)
  --min-cov                     minimum coverage of bc to count it (default 3)
  --min-frac                    minimum fraction of bc map to single insert (default 0.5)
  --aligner                     exact (default), global or mem
  --max-edits                   Maximum full-length edit distance (nonnegative integer, required for global)
  --exact-strand                orientation of the insert relative to the FASTA, forward (default), reverse or both
  --min-overlap                 minimum paired-end insert overlap in bases (default 15)
  --max-mismatch-pct            maximum percentage difference in the overlap (default 8)
  --mapq                        minimum BWA primary mapping quality (default 30)
  --baseq                       minimum Phred+33 quality at each barcode base (default 30)
  --bc-length                   required barcode length (default 0, accepts any nonempty length)
  --cigar                       required BWA primary CIGAR, e.g. 100M (default unrestricted)
  --outdir                      The output directory where the results will be saved and what will be used as a prefix (default outs)
  --split                       Number read entries per fastq chunk for faster processing (default: 2000000)
  --labels                      tsv with the oligo pool fasta and a group label (ex: positive_control) if no labels desired a file will be automatically generated

.. --variants                    tsv with reference_name variant_positions ref_bases alt_bases, only input for variant analyses workflow

Matching and filtering
----------------------

The default exact method compares the entire insert against design FASTA entries
in their recorded 5′ to 3′ orientation. For paired reads the merged insert has the
orientation of ``--fastq-insert``. The paired-end merger reverse-complements the
mate internally. The barcode stays associated with its original cluster.

Select the expected insert orientation for the library with ``--exact-strand``
or the Nextflow configuration key ``params.exactStrand``.

- ``forward`` (default) compares the read directly to each design as written.
- ``reverse`` compares the read to the reverse complement of each design.
- ``both`` allows either orientation for unstranded data and reproduces the
  previous bidirectional exact search.

If two IDs encode a nonpalindromic sequence and its reverse complement, each
can receive distinct barcodes in either directional mode. In ``both`` mode,
a read from this pair matches both IDs and is classified as ambiguous.
Identical sequences under different IDs remain ambiguous when matched;
a palindrome with one ID is unique. Full-length matching requires resolved
A/C/G/T bases at every position. A substitution, indel or partial-only match
supplies no support.

Paired-end inserts are merged with ``fastq-join -m 15 -p 8`` by default.
``--min-overlap`` sets ``-m`` and ``--max-mismatch-pct`` sets ``-p``.
The equivalent Nextflow configuration keys are ``params.minOverlap`` and
``params.maxMismatchPct``. These parameters apply to association inserts.

For global matching, specify ``--aligner global --max-edits N`` and the same
``--exact-strand`` orientation options as for exact matching. Edlib's global
(NW) mode computes the minimum number of single-base substitutions, insertions
and deletions over both complete sequences. Differences at either end count.
For example, a 99-base read can match a 100-base design at distance one. An
insertion and a deletion in a read of unchanged length cost two edits.
An unresolved base in a read or design precludes a match to that sequence.

All CREs at the lowest distance within the limit are considered. One distinct
CRE gives a unique match. Ties between CREs are ambiguous, including duplicate
design sequences. Two orientations of the same CRE count as one candidate.
An exact match has distance zero and takes precedence over more distant designs.
At a limit of zero, assignments agree with exact matching under the same strand
setting. The limit is independent of the paired-end overlap mismatch percentage.
The design index uses disjoint sequence blocks to find candidates for Edlib
without requiring an all-by-all comparison on typical inputs.
`Edlib global alignment <https://github.com/Martinsos/edlib#alignment-methods>`_

To reproduce BWA-MEM mapping, select ``--aligner mem``. It searches both strands and uses
primary mapped reads that meet the MAPQ and optional CIGAR filters. A
zero or negative MAPQ cutoff admits low-confidence primary placements,
including a placement chosen by BWA among tied references. Both full-insert modes skip BWA indexing and BAM generation.

A matched read contributes one barcode observation when every base meets the
minimum quality, the barcode contains no unresolved ``N`` or ``.`` base and its length satisfies any
``--bc-length`` setting. For each barcode, count the supporting observations
per CRS. A CRS qualifies when its count reaches ``--min-cov`` and its fraction
of all accepted observations for that barcode reaches ``--min-frac``.
The barcode is assigned only if exactly one CRS qualifies. For example, at
thresholds 3 and 0.5 a 3-to-3 split leaves the barcode unassigned.
The top-50 barcode exclusion applies only to the named QC tables.

Output
======

Published files are under ``<outdir>/<name>/``.

``<name>_association_reads.tsv.gz`` (exact and global)
    One row for each analyzed insert in input order. The six shared columns are ``read_id``
    (the first field of the original forward insert header, including any mate suffix),
    ``barcode``, ``min_barcode_phred``, ``match_status``, ``cre`` and ``read_filter``.
    Global mode appends ``edit_distance``, the minimum for a unique or tied match,
    or an empty value if unmatched. A unique match has a CRE ID even if its barcode fails a read-level
    filter. Ambiguous and unmatched reads have an empty CRE and a filter value of
    ``not_evaluated``. For paired inserts, the QC field ``failed_merge`` counts
    pairs that did not produce an insert for matching.
``<name>_association.bam``, ``<name>_association.bam.bai`` (BWA)
    Coordinate-sorted alignments across all chunks and their index. Unmapped and
    nonprimary alignments are included. QNAME is the original forward insert ID.
    If SAM cannot represent that ID in QNAME, the ``oi:Z`` tag contains the
    percent-encoded original ID. Each alignment carries the barcode in ``BC:Z``,
    the minimum barcode Phred score in ``bq:i``, the read's match status in
    ``xm:Z`` and its read-level filter decision in ``xf:Z``. For example,
    ``samtools view <name>_association.bam <CRE_ID>`` retrieves alignments
    overlapping a design entry. Use the filtered assignment dictionary to see
    which barcodes passed the later coverage and fraction thresholds.
``<name>_filtered_coords_to_barcodes.pickle``
    Count-workflow input. It maps each CRS with barcode evidence to the set of
    barcodes passing coverage, fraction and uniqueness filters.
``<name>_coords_to_barcodes.pickle``, ``<name>_barcode_counts.pickle``
    The first maps each CRS to a list containing one barcode per accepted observation.
    The second gives the total accepted support per barcode.
``<name>_association_qc.tsv``
    One row per library. ``raw_inserts`` counts input clusters and ``analyzed_inserts``
    counts joined pairs or single-end inserts. Their difference is ``failed_merge``.
    ``exact_strand`` records the exact or global orientation and is empty for BWA-MEM.
    A global run also records ``max_edits``.
    Before barcode quality filtering, an analyzed insert is classified as
    ``unique`` (exact or global), ``primary`` (BWA), ``ambiguous`` or ``unmatched``.
    The latter includes BWA alignments failing MAPQ or CIGAR filters. Rejected barcode
    observations are counted once, in order of quality, unresolved base
    (``rejected_barcode_N`` includes ``.``), then length. Accepted
    observations precede per-barcode coverage and fraction filtering.
``count_fastq.txt``, ``count_merged.txt``
    Four times the raw cluster count (historical FASTQ line-count format), and the
    analyzed insert count, respectively.
``design_rmIllegalChars.fa``, ``label_rmIllegalChars.txt``
    Design and labels with normalized identifiers.
``<name>_barcodes_per_candidate*.feather``, ``*.png``, ``*_count_summary.txt``
    Per-CRS barcode summaries and plots. The suffixes distinguish observation
    count, distinct barcodes, exclusion of the top 50 by total support, and both.
