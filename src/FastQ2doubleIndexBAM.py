#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Modified in the ziczhang/MPRAflow maintenance fork.

"""
Extract the index sequence from the middle and end of an Illumina run. Separates reads for Paired End runs.

:Author: Martin Kircher
:Contact: mkircher@uw.edu
:Date: *06.12.2019
:Type: tool
:Input: fasta, fastq
:Output: BAM

"""

import sys
import os
import string
from contextlib import ExitStack
from itertools import zip_longest
table = str.maketrans('.','N')

import pysam
from collections import defaultdict
from library import read_fastq
from optparse import OptionParser,OptionGroup

ireadlength1 = None
ireadlength2 = None

INF_QUALITY = 200

def get_min_qual(qualstring,qualN):
  cmin = INF_QUALITY
  allowZero = 1
  for pos,i in enumerate([ord(x)-33 for x in qualstring]):
    if (len(qualN) > pos) and qualN[pos] == "N": continue
    if allowZero > 0 and i == 0: allowZero -= 1
    elif i < cmin: cmin = i
  return cmin

def read_sequence_file(infile,sec_read_start=None):
  global options
  global ireadlength1,ireadlength2
  if ireadlength2 != 0:
    ireadl2 = -ireadlength2
  else:
    ireadl2 = None
  # seqid,oindseq1,oindqual1,oindseq2,oindqual2,r1,q1,r2,q2
  if options.nextera and ireadl2 != None:
    for seqid, seq, qual in read_fastq(infile):
      seq = seq.translate(table)
      if qual != None and options.qualityoffset != 33: qual = "".join([chr(ord(x)-options.qualityoffset+33) for x in qual])
      if sec_read_start == None: 
        if qual != None:
          yield seqid,seq[-(ireadlength1+ireadlength2):-ireadlength2],qual[-(ireadlength1+ireadlength2):-ireadlength2],seq[-ireadlength2:],qual[-ireadlength2:],seq[:-(ireadlength1+ireadlength2)],qual[:-(ireadlength1+ireadlength2)],None,None
        else:
          yield seqid,seq[-(ireadlength1+ireadlength2):-ireadlength2],None,seq[-ireadlength2:],None,seq[:-(ireadlength1+ireadlength2)],None,None,None
      else:
        if qual != None:
          yield seqid,seq[(sec_read_start-ireadlength1-ireadlength2):(sec_read_start-ireadlength2)],qual[(sec_read_start-ireadlength1-ireadlength2):(sec_read_start-ireadlength2)],seq[(sec_read_start-ireadlength2):(sec_read_start)],qual[(sec_read_start-ireadlength2):(sec_read_start)],seq[:(sec_read_start-ireadlength1-ireadlength2)],qual[:(sec_read_start-ireadlength1-ireadlength2)],seq[sec_read_start:],qual[sec_read_start:]
        else:
          yield seqid,seq[(sec_read_start-ireadlength1-ireadlength2):(sec_read_start-ireadlength2)],None,seq[(sec_read_start-ireadlength2):(sec_read_start)],None,seq[:(sec_read_start-ireadlength1-ireadlength2)],None,seq[sec_read_start:],None

  else:
    for seqid, seq, qual in read_fastq(infile):
      seq = seq.translate(table)
      if qual != None and options.qualityoffset != 33: qual = "".join([chr(ord(x)-options.qualityoffset+33) for x in qual])
      if sec_read_start == None:
        if qual != None:
          yield seqid,seq[-ireadlength1:],qual[-ireadlength1:],"",None,seq[:-ireadlength1],qual[:-ireadlength1],None,None
        else:
          yield seqid,seq[-ireadlength1:],None,"",None,seq[:-ireadlength1],None,None,None
      else:
        if qual != None:
          if ireadl2 == None:
            yield seqid,seq[(sec_read_start-ireadlength1):sec_read_start],qual[(sec_read_start-ireadlength1):sec_read_start],"",None,seq[:(sec_read_start-ireadlength1)],qual[:(sec_read_start-ireadlength1)],seq[sec_read_start:],qual[sec_read_start:]
          else:
            yield seqid,seq[(sec_read_start-ireadlength1):sec_read_start],qual[(sec_read_start-ireadlength1):sec_read_start],seq[ireadl2:],qual[ireadl2:],seq[:(sec_read_start-ireadlength1)],qual[:(sec_read_start-ireadlength1)],seq[sec_read_start:ireadl2],qual[sec_read_start:ireadl2]
        else:
          if ireadl2 == None:
            yield seqid,seq[(sec_read_start-ireadlength1):sec_read_start],None,"",None,seq[:(sec_read_start-ireadlength1)],None,seq[sec_read_start:],None
          else:
            yield seqid,seq[(sec_read_start-ireadlength1):sec_read_start],None,seq[ireadl2:],None,seq[:(sec_read_start-ireadlength1)],None,seq[sec_read_start:ireadl2],None

# Step 1: Match FASTQ read IDs before yielding barcode reads and their optional UMI.
def read_paired_fastqs(paths):
  with ExitStack() as stack:
    streams = [stack.enter_context(pysam.FastxFile(path)) for path in paths]
    for index, records in enumerate(zip_longest(*streams), 1):
      if None in records:
        raise ValueError(f"FASTQ record count differs at record {index}: {paths}")
      ids = [r.name.rsplit("/", 1)[0] if r.name.endswith(("/1","/2","/3")) else r.name for r in records]
      if len(set(ids)) != 1:
        raise ValueError(f"FASTQ identifiers differ at record {index}: {ids}")
      if any(not r.sequence or r.quality is None or len(r.sequence) != len(r.quality) for r in records):
        raise ValueError(f"Invalid FASTQ sequence or quality at record {index}: {ids[0]}")
      fw, rev = records[:2]
      umi = records[2] if len(records) == 3 else None
      yield ids[0], "", None, umi.sequence.translate(table) if umi else "", umi.quality if umi else None, fw.sequence.translate(table), fw.quality, rev.sequence.translate(table), rev.quality

parser = OptionParser("%prog [options] seq_files")
parser.add_option("-p","--PIPE",dest="pipe",help="Read from and write to PIPE",default=False,action="store_true")
parser.add_option("--paired-fastq", action="store_true", help="Read synchronized forward, reverse and optional UMI FASTQ files.")
parser.add_option("-s","--start",dest="start",help="First base of the second read (default None)",type='int')
parser.add_option("-l","--ireadlength",dest="ireadlength1",help="Length of index read (in case it is longer than the indexes in the index file provided)",type="int",default=0)
parser.add_option("-m","--2nd_ireadlength",dest="ireadlength2",help="Length of a second index read (in case it is longer than the indexes in the index file provided)",type="int",default=0)
parser.add_option("--qualityoffset",dest="qualityoffset",help="Offset of quality scores in FastQ input file (default 33)",type="int",default=33)
parser.add_option("--nextera",dest="nextera",help="Order of reads like Nextera",default=False, action="store_true")
parser.add_option("-r","--RG",dest="readgroup",help="Set read group for all reads",default="")

group = OptionGroup(parser, "Quality filtering of index read")
group.add_option("-q","--quality",dest="quality",help="Minimum quality score of bases in both indexes (default 0:off)",type='int',default=0)
group.add_option("--qualityN",dest="qualityN",help="Consider subset of bases for quality score filter (e.g. NyyyyyN removes first and last base)",default="")
group.add_option("--2nd_qualityN",dest="qualityN_2nd",help="Consider subset of bases for quality score filter (e.g. NyyyyyN removes first and last base)",default="")
parser.add_option_group(group)

group = OptionGroup(parser, "Output options")
group.add_option("-o", "--outdir", dest="outdir", help="Create output files in another directory.")
group.add_option("", "--outprefix", dest="outprefix", help="Prefix for output files (default 'demultiplex').",default="demultiplex")
group.add_option("", "--SAM", dest="SAM", help="Output SAM not BAM.",default=False,action="store_true")
group.add_option("--summary",dest="summary",help="Show summary for reads writen to separate files",default=False,action="store_true")
group.add_option("-v", "--verbose", dest="verbose", help="Turn all messages on",default=False,action="store_true")
parser.add_option_group(group)

(options, args) = parser.parse_args()

if options.paired_fastq and (not options.pipe or len(args) not in (2, 3)):
  parser.error("--paired-fastq requires -p and forward, reverse, and optional UMI files")
if options.paired_fastq and (options.qualityoffset != 33 or options.quality or options.start or options.nextera or options.ireadlength1 or options.ireadlength2):
  parser.error("--paired-fastq uses Phred+33 and separate, untrimmed FASTQ records")

if options.outprefix == "":
  sys.stderr.write("Outprefix can not be empty!\n")
  sys.exit()

if options.outdir != None and not os.path.isdir(options.outdir):
  sys.stderr.write("Output folder does not exist!\n")
  sys.exit()
elif options.outdir == None:
  options.outdir = ""
else:
  options.outdir = options.outdir.rstrip('/')+'/'

if ((options.start != None) and (options.start > 0)):
  options.start-=1
else:
  options.start=None

ireadlength1 = options.ireadlength1
ireadlength2 = options.ireadlength2

options.qualityN = options.qualityN.upper()
options.qualityN_2nd = options.qualityN_2nd.upper()

#sys.stderr.write("%d %d %d %s %s\n"%(ireadlength1,ireadlength2,options.start,isdoubleIndex,options.index))

## CREATE OUTPUT FILE(S)/STREAM
fileflags = 'wb'
if options.SAM: fileflags = 'w'
SAMheader = {'HD': {'VN': '1.4', 'SO': 'queryname'}}
if options.readgroup != "":
  SAMheader['RG'] = [{'ID': options.readgroup, "PL":"Illumina", "LB": options.readgroup, "SM": options.readgroup }]

if options.verbose: sys.stderr.write("Creating output file/stream...\n")
outfiles = {}

if options.pipe:
  if options.verbose: sys.stderr.write("BAM/SAM output on stdout...\n")
  outfiles[None] = [pysam.AlignmentFile( "-", fileflags, header = SAMheader),0,None]
else:
    outfilename = options.outdir+options.outprefix+".bam"
    if options.verbose: sys.stderr.write("Creating: %s\n"%outfilename)
    outfiles[None] = [pysam.AlignmentFile( outfilename , fileflags, header = SAMheader),0,None]

files = args
if options.pipe: files = [None]

for filename in files:
  if filename == None:
    infile = sys.stdin
  else:
    infile = open(filename)

  records = read_paired_fastqs(args) if options.paired_fastq else read_sequence_file(infile,sec_read_start=options.start)
  for seqid,oindseq1,oindqual1,oindseq2,oindqual2,r1,q1,r2,q2 in records:
    #print seqid,oindseq1,oindqual1,oindseq2,oindqual2,r1,q1,r2,q2
    is_qcfail = False
    cind = None
    tags = []

    minqual1 = INF_QUALITY
    if options.quality > 0 and ireadlength1 > 0: minqual1 = get_min_qual(oindqual1,options.qualityN)
    minqual2 = INF_QUALITY
    if options.quality > 0 and ireadlength2 > 0: minqual2 = get_min_qual(oindqual2,options.qualityN_2nd)
    if ireadlength2 == 0: indseq2 = None

    if (ireadlength1 > 0) and (ireadlength2 > 0):
      if (minqual1 < options.quality) or (minqual2 < options.quality): is_qcfail = True
    elif (ireadlength1 > 0):
      if (minqual1 < options.quality): is_qcfail = True
    elif (ireadlength2 > 0):
      if (minqual2 < options.quality): is_qcfail = True

    if r2 != None and len(r2) == 0:
      r2 = None
      q2 = None

    if options.readgroup != "": tags.append(("RG",options.readgroup))

    if (len(oindseq1) != 0):
      tags.append(("XI",oindseq1))
      tags.append(("YI",oindqual1))
    if (len(oindseq2) != 0):
      tags.append(("XJ",oindseq2))
      tags.append(("YJ",oindqual2))

    if is_qcfail: tags.append(("ZQ","I"))
    forward = pysam.AlignedSegment()
    forward.qname = seqid
    forward.seq = r1
    if q1 != None: forward.qual = q1
    else: forward.qual = "*"
    forward.is_unmapped = True
    forward.is_qcfail = is_qcfail
    forward.tags = tags
    forward.pos = -1
    forward.mpos = -1
    if r2 != None:
      forward.is_read1 = True
      forward.is_paired = True
      reverse = pysam.AlignedSegment()
      reverse.qname = seqid
      reverse.is_read2 = True
      reverse.is_paired = True
      reverse.seq = r2
      if q2 != None: reverse.qual = q2
      else: reverse.qual = "*"
      reverse.pos = -1
      reverse.mpos = -1
      reverse.is_qcfail = is_qcfail
      reverse.is_unmapped = True
      forward.mate_is_unmapped = True
      reverse.mate_is_unmapped = True
      reverse.tags = tags
      outfiles[None][1]+=1
      outfiles[None][0].write(forward)
      outfiles[None][0].write(reverse)
    else:
      outfiles[None][1]+=1
      outfiles[None][0].write(forward)

  # REMOVE EMPTY FILES AND PRINT SUMMARY
  summary = []
  closed = False
  for tag,value in outfiles.items():
    if value[2] != None and not closed: 
      value[0].close()
      close = True
    if value[1] == 0 and value[2] != None:
      try:
        if options.verbose: sys.stderr.write("Removing: %s\n"%(value[2]))
        os.remove(value[2])
      except: sys.stderr.write("Error: Removing output file %s\n"%(value[2]))
    elif options.summary:
      sys.stderr.write("Summary: Wrote %10d sequences\n"%value[1])

  if filename != None:
    infile.close()
