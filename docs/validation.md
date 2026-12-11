# Association and count validation

## Bounded full-length association with Edlib

The exact and global workflows were compared on the same archived 25,000 paired inputs per library described below. Both used the forward design orientation and identical barcode filters. Global matching allowed one edit for this comparison. An independent calculation enumerated every possible one-base substitution, insertion and deletion for each merged insert that lacked an exact match and looked up the resulting strings in the design. It reproduced all 64,907 global read decisions, including ties, their edit distances and barcode filter decisions, and the resulting per-CRE support counts.

| Library | Merged reads | Exact unique | Global unique | Newly unique at distance 1 | Newly ambiguous at distance 1 | Global unmatched |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| pilot | 23,749 | 21,909 | 23,439 | 1,530 | 0 | 310 |
| HepG2lib | 18,837 | 16,146 | 17,503 | 1,357 | 0 | 1,334 |
| WTC11lib | 22,321 | 19,583 | 20,613 | 1,030 | 1,080 | 526 |

Across the three samples, the 3,917 newly unique reads comprised 3,648 single-base substitutions and 269 single-base insertions relative to the matched designs. All designs were 100 bases and every merged read in these samples was at least 100 bases. A one-base deletion therefore had no real-data example at this cutoff. Synthetic reads tested both internal and terminal deletions.

WTC11lib also had 102 ambiguous exact hits, for 1,182 ambiguous global hits in total. Unique reads in this table precede barcode filtering. These comparisons verify the implementation. The biological origin of reads assigned only after allowing edits remains unknown.

On the same pilot sample, the retained BWA-MEM option reproduced the previous assignment dictionaries, QC and all 23,762 SAM records, including alignment coordinates, CIGAR strings and barcode tags.

## Temporary work and association evidence

The previous and revised workflows processed the first 25,000 paired inserts from the saved preparation chunks for each library. The archived data retain the insert reads and qualities, barcode sequence and minimum barcode Phred score. The comparison used those values with fixture read IDs and uniform barcode qualities equal to the recorded minimum. The original FASTQs were unavailable at their recorded location. This check covers the sampled association results. The full-library metrics elsewhere in this report come from earlier runs.

| Library | Input pairs | Joined pairs | Unique exact matches | Ambiguous | Unmatched | Passed read-level filters |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| pilot | 25,000 | 23,749 | 21,909 | 0 | 1,840 | 10,621 |
| HepG2lib | 25,000 | 18,837 | 16,146 | 0 | 2,691 | 10,055 |
| WTC11lib | 25,000 | 22,321 | 19,583 | 102 | 2,636 | 13,015 |

The QC tables, per-CRE support, filtered barcode dictionaries and barcode summary tables agreed with the previous implementation in all three samples. An independent lookup of the old merged inserts against the design FASTAs reproduced all six fields of each of the 64,907 published exact-match rows. Tests with synthetic FASTQs additionally cover original read IDs with mate suffixes, filtered and unmapped records, and indexed BWA output from one or multiple chunks.

A separate run used the NAS for both the launch directory and published results and the local SSD for temporary work. The indexed pilot BWA aln BAM contained all 23,749 merged inputs and remained readable after cleanup. Alignment flags, coordinates, CIGAR strings, mapping qualities and aggregate QC matched the previous workflow on this sample. All mapped reads had MAPQ 0 or 25, so the default MAPQ cutoff of 30 admitted zero observations in both versions. With BWA MEM and the same cutoff, 9,858 observations passed all read-level filters. Their CRE and barcode support could be reconstructed from the BAM tags. The complete test suite also passed from the relocated checkout (31 tests).

## Barcode input checks, MPRAnalyze intersection and saturation-mutagenesis outputs

Association rejects the reserved FASTA ID `no_BC` before reading the FASTQs and counts a barcode containing `.` as an unresolved barcode under the existing QC rules. The three saved directional designs contained no reserved ID. Their pre-assignment support tables contained no dotted barcode among 36,683 distinct accepted barcodes in pilot, 1,241,335 in HepG2lib and 1,195,529 in WTC11lib. Synthetic reads exercised the exclusion with exact matching and BWA.

For MPRAnalyze, `--merge_intersect true` requires the barcode to occur in both fractions of the same replicate. Synthetic runs checked the final matrices, including missing replicate values and an empty intersection. With minimum DNA and RNA counts of zero, the revised merge was also compared against the independently joined barcode tables from the previous full runs. Counts below represent barcode–replicate pairs before filtering by CRE assignment.

| Library | DNA or RNA | Both DNA and RNA | Differences in barcode ID or counts |
| --- | ---: | ---: | ---: |
| pilot | 130,670 | 93,726 | 0 |
| HepG2lib | 7,280,822 | 3,199,073 | 0 |
| WTC11lib | 5,167,380 | 2,143,467 | 0 |

The complete saturation-mutagenesis workflow ran on a subset of the bundled TERT-GBM data. We took 40 barcodes each from wild type and the two most common single-substitution groups observed with positive counts in all three replicates (254 A>G and 278 G>A). With two replicates, the previous combined model reported only 254 A>G. The revised workflow reported both variants in both matrix types and produced all eight expected PNGs, including the two-variant correlation plots. A three-replicate run produced all 14 PNGs. Pooled coefficients, standard errors, t statistics and p-values agreed with a direct least-squares calculation from the count inputs in both runs (maximum absolute difference below 2 × 10⁻¹³). For three replicates, the maximum coefficient difference from the previous implementation was below 10⁻¹⁴. The regression suite also covers one and four replicates, aliased variant columns, and undefined correlations.

## Directional association on three e2MPRA libraries

The exact matcher uses the orientation of the first insert FASTQ. Its default, `--exact-strand forward`, compares that sequence with the design FASTA as written. Across 86,962,380 merged inserts in the three libraries, no read matched only the reverse complement of a design. The comparison below holds all barcode filters and the 15 bp minimum overlap fixed. [Association options](association.rst)

| Library | CREs with assigned barcodes, both → forward | Assigned barcodes, both → forward | Ambiguous exact reads, both → forward |
| --- | ---: | ---: | ---: |
| pilot | 341 → 399 (400 designed) | 28,613 → 32,276 | 567,188 → 0 |
| HepG2lib | 6,298 → 6,298 (6,592 designed) | 980,242 → 980,242 | 0 → 0 |
| WTC11lib | 4,153 → 4,153 (4,619 designed) | 978,139 → 978,139 | 206,304 → 206,304 |

All 58 pilot IDs in the 29 reverse-complement pairs recovered barcode assignments. Together they received 3,750 barcodes after the Q30, length, coverage and fraction filters. For example, `SLEA_top_03` and `SLEA_top_44` received 54 and 52 barcodes, respectively. Each pilot replicate had at least five observed barcodes for all 399 measured CREs. The one remaining pilot design had no assigned barcode in either run. WTC11 has 12 pairs of identical same-orientation sequences. Orientation gives no evidence to distinguish the members of these pairs.

The pilot association was rerun through Nextflow from its original FASTQs. The other two libraries used all previously merged reads with the production matcher and assignment filter. In both larger libraries every barcode retained its previous assignment. CRE counts and activity were recomputed in all nine replicates from the same DNA/RNA molecule totals, and independently checked against the barcode-level tables. The DNA/RNA barcode merging and UMI rules were unchanged in this comparison.

## Previous bidirectional DSL2 run (December 2026)

The November 2026 baseline used BWA aln with a 100M CIGAR filter and a 6 bp minimum insert overlap. The DSL2 run used full-length exact matching on both strands and a 15 bp minimum. Both used an 8% maximum overlap difference, minimum barcode quality Q30, at least three supporting reads and a support fraction of at least 0.5. Each library included three paired DNA/RNA replicates.

| Library | Merged inserts, old → new | Ambiguous exact reads (15 bp) | Assigned barcodes, old → new | CREs with assigned barcodes, old → new | Replicate Pearson (new) | Replicate Spearman (new) |
| --- | --- | --- | --- | --- | --- | --- |
| pilot | 5,330,501 → 5,330,474 | 567,188 | 31,937 → 28,613 | 399 → 341 | 0.9916–0.9925 | 0.9838–0.9857 |
| HepG2lib | 29,996,527 → 29,991,093 | 0 | 980,242 | 6,298 | 0.9325–0.9705 | 0.9378–0.9720 |
| WTC11lib | 51,642,165 → 51,640,813 | 206,304 | 981,535 → 978,139 | 4,173 → 4,153 | 0.9857–0.9955 | 0.9513–0.9836 |

The correlation ranges cover all three replicate pairs. Each pair uses CREs observed with at least five barcodes in both replicates under both workflows. Ambiguous reads match multiple design IDs over the entire insert before barcode filtering. Sequence-level ambiguity limits coverage for designs shared across IDs or opposite strands. The analyses used fixed thresholds and treated published activities as a separate comparison.

All 18 DNA and RNA samples were compared by individual barcode–UMI key. The pilot retained all 4,846,286 molecules with identical read multiplicities. HepG2 gained 102 molecules and WTC11 gained 55. All previously observed molecule keys were retained. In one read from each of these larger libraries, the previous overlap search shifted a repetitive barcode by 1 or 3 bases and produced an overlong sequence. The fixed-length consensus retained the 15-base barcode. These are two verified examples.

The standard workflows reproduced each reported CRE's molecule sums, eligible barcode count and normalized activity from the per-sample molecule tables in all nine replicates. Full count runtime on this host was 0:20 for pilot, 15:20 for HepG2 and 12:53 for WTC11. Storage and parallelism differed across measurements. The old HepG2 count resumed an interrupted run. The final installed source passed 23 tests on Linux. Saturation-mutagenesis tests exercised variant assignment, matrix generation and workflow routing. R model coefficients and plot values were outside these tests.

Create the runtime with `conda env create -f environment.yml`. To reproduce the previous bidirectional study runs, use `--aligner exact --exact-strand both --min-overlap 15 --max-mismatch-pct 8 --baseq 30 --min-cov 3 --min-frac 0.5 --bc-length 15` for association and `--bc-length 15 --umi-length 16 --thresh 5` for count. The default within-replicate union was used for the main comparison. The intersection was checked separately in all three libraries. [Association CLI](association.rst) · [Count CLI](count.rst)

## Previous BWA / DSL1 baseline (November 2026)

The standard association and count workflows processed all three e2MPRA libraries, each with three paired DNA/RNA replicates. Independent calculations reproduced the raw molecule totals, observed barcode counts and normalized activity for every reported cis-regulatory element (CRE) in all nine replicates. Each distinct barcode–UMI pair counted as one molecule per sample. [e2MPRA study](https://doi.org/10.1038/s41467-026-68422-3)

The union includes a barcode observed in either DNA or RNA within a replicate. The intersection requires observations in both fractions. The table gives the number of CREs with at least five eligible barcodes in each replicate and the range of median absolute differences in log2 activity across replicates. Each comparison with the published table used CREs qualifying in both the run and the published table. [Published CRE tables](https://github.com/ziczhang/e2MPRA_analysis/tree/07dc0166f31c99bf390c3ef261b9e69c0a05f4c3/data)

| Library | CREs with an assigned barcode / designed | CREs with ≥5 barcodes, union (replicates 1/2/3) | CREs with ≥5 barcodes, intersection (1/2/3) | Difference from published, union | Difference from published, intersection |
|---|---:|---:|---:|---:|---:|
| Pilot | 399 / 400 | 399 / 399 / 399 | 399 / 399 / 399 | 0.0054–0.0056 | 0.0119–0.0209 |
| HepG2 | 6,298 / 6,592 | 6,035 / 6,038 / 6,039 | 6,010 / 6,036 / 6,026 | 0.0233–0.0298 | 0.0381–0.0648 |
| WTC11 | 4,173 / 4,619 | 4,169 / 4,169 / 4,169 | 4,169 / 4,169 / 4,169 | 0.0147–0.0168 | 0.0710–0.1317 |

Thirteen regression tests passed on Linux with Python 3.12 and Nextflow 22.10.6. Synthetic inputs exercised FASTQ synchronization, barcode quality, ambiguous assignments, inclusive DNA/RNA count thresholds and replicate aggregation. In a full pilot comparison using the same alignments, the corrected Q30 filter excluded 2,237,174 low-quality barcode observations. Both versions retained 399 CREs.

On this host, the WTC11 association and count stages took 18 and 52 minutes respectively. GNU time reported peak resident memory of 9.27 and 0.95 GiB for the respective commands. Concurrent processes can increase total memory demand. The HepG2 count run resumed after an interruption, and storage and parallelism varied across runs.

The published tables contain CRE-level summaries. Agreement with them cannot establish the correct assignment of an individual barcode. In particular, reverse-complement designs can remain ambiguous under the study's permissive mapping-quality setting.

### Reproducing the previous library settings

The historical DSL2 checkout used `--aligner aln --mapq -1 --cigar 100M --min-cov 3 --min-overlap 6` with the study’s trimmed insert mates, barcode FASTQ, design FASTA and default Q30 barcode quality. Reproducing that BWA-backtrack analysis requires the earlier checkout. Pass the resulting assignment dictionary, its matching design and the replicate CSV to count. Set `--bc-length 15 --umi-length 16 --thresh 5`. To evaluate the intersection, add `--merge_intersect true` and use a separate output directory. [Input formats and example commands](quickstart.rst)

The full before/after comparison used the pilot library. The larger libraries used matched input subsets for before/after comparisons and full inputs for the maintained workflows. Saturation-mutagenesis testing covered the Python variant-matrix generators. The model-fitting workflow was outside this validation.
