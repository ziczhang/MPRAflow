#!/usr/bin/env python3
# -*- coding: ASCII -*-
# Modified in the ziczhang/MPRAflow maintenance fork.

"""

:Author: Martin Kircher
:Contact: mkircher@uw.edu
:Date: *18.07.2016
"""

import sys, os
from optparse import OptionParser
from collections import defaultdict
import gzip

def selColumnsToVector(selColumns,lenColumns):
  selColumns.sort()
  last = 0
  res = ""
  for elem in selColumns:
    res += (elem-last)*"0\t"+"1\t"
    last=elem+1
  res += (lenColumns-last)*"0\t"
  return res.rstrip()

def sharedPrefix(str1,str2):
  counter = 0
  for i in range(min(len(str1),len(str2))):
    if str1[i] == str2[i]: counter+=1
    else: break
  return counter

def sharedPostfix(str1,str2):
  counter = 0
  for i in range(1,min(len(str1),len(str2))+1):
    if str1[-i] == str2[-i]: counter+=1
    else: break
  return counter
    
parser = OptionParser("%prog [options] filename")
parser.add_option("-a","--assignment", dest="assignment", help="Assignment of variants and tags (def '../assignment/LDLR.variants.txt.gz')",default="../assignment/LDLR.variants.txt.gz")
#parser.add_option("-i","--InDels", dest="InDels", help="Keep barcodes with InDels (def Off)",default=False,action="store_true")
#parser.add_option("-e","--IgnoreInDels", dest="IgnoreInDels", help="Ignore InDel annotations for barcodes (def Off)",default=False,action="store_true")
parser.add_option("-v","--verbose", dest="verbose", help="Turn on verbose output (def Off)",default=False,action="store_true")
(options, args) = parser.parse_args()

if not os.path.exists(options.assignment):
  sys.stderr.write("Error: Assignment file does not exist\n")
  sys.exit(1)

if len(args) != 1:
  sys.stderr.write("Error: Only one count file allowed as input.\n")
  sys.exit(1)
else:
  filename = args[0]
  
if not os.path.exists(filename):
  sys.stderr.write("Error: Input file does not exist.\n")
  sys.exit(1)
  
variants = defaultdict(set)
allVariants = set()
poolCounts = {}
isWT = set()

lPrefix = None
infile = gzip.open(options.assignment, "rt") if options.assignment.endswith(".gz") else open(options.assignment)
for line in infile:
  if line.startswith('#'): continue
  fields = line.rstrip().split()
  wrongIndel = False
  newfields = [fields[0]]
  for elem in fields[1:]:
    #"IRF6:616:ATTT>ATT"
    var=elem.split(":")
    if (len(var[2]) == 3): 
      if int(var[1]) > 20:
        newfields.append(elem)
      else:
        wrongIndel = True
        break
    else:
      ref,alt = var[2].split(">")
      pos = int(var[1])
      trim = sharedPostfix(ref,alt)
      if trim > 0:
        ref = ref[:-trim]
        alt = alt[:-trim]
      offset = sharedPrefix(ref,alt)
      if offset > 0:
        pos+=offset
        ref=ref[offset:]
        alt=alt[offset:]
      if len(ref) == 0: ref = "."
      if len(alt) == 0: alt = "."
      if len(ref) == 1 and (ref != ".") and alt == "." and pos > 20:
        newfields.append("%s:%d:%s>%s"%(var[0],pos,ref,alt))
      else:
        wrongIndel = True
        break
  if wrongIndel: continue
  fields=newfields
  if len(fields) == 1:
    isWT.add(fields[0])
    #fields.append("WT:0:X>X")
  for elem in fields[1:]:
    #if options.IgnoreInDels:
      #var=elem.split(":")[-1]
      #if (len(var) != 3) or ("." in var): continue
    fkey = elem.split(":")
    
    if lPrefix == None: lPrefix = len(fkey[0])
    elif len(fkey[0]) < lPrefix: lPrefix = len(fkey[0])
    allVariants.add((int(fkey[1]),elem))
    variants[fields[0]].add(elem)
  tags = fields[0].split(',')
  if len(tags) > 1:
    for tag in tags:
      if tag in poolCounts and poolCounts[tag] != fields[0]:
        sys.exit(f"Barcode {tag} belongs to multiple pools")
      poolCounts[tag]=fields[0]
infile.close()

if options.verbose: sys.stderr.write("Read %d variant to barcode assignments\n"%(len(variants)))

poolCountVal1 = defaultdict(int)
poolCountVal2 = defaultdict(int)

infile = gzip.open(filename, "rt") if filename.endswith(".gz") else open(filename)
for line in infile:
  if line.startswith('#'): continue
  fields = line.rstrip().split()
  if len(fields) > 2:
    if fields[0] in poolCounts:
      val1 = int(fields[1])
      val2 = int(fields[2])
      poolCountVal1[poolCounts[fields[0]]]+=val1
      poolCountVal2[poolCounts[fields[0]]]+=val2
infile.close()

if options.verbose: sys.stderr.write("Read %d variants\n"%(len(allVariants)))

lPrefix = (lPrefix or 0) + 1
columnAssignment = {}
header = "#Barcode\tDNA\tRNA\t"
for ind,(pos,variant) in enumerate(sorted(allVariants)):
  columnAssignment[variant]=ind
  header += variant[lPrefix:].replace(":","_").replace(">",".").replace("..",".d")+"\t"
header = header.rstrip()
sys.stdout.write(header+"\n")

totalVarColumns = len(allVariants)
del allVariants

infile = gzip.open(filename, "rt") if filename.endswith(".gz") else open(filename)
for line in infile:
  if line.startswith('#'): continue
  fields = line.rstrip().split()
  if len(fields) < 3: continue
  barcode = fields[0]
  if barcode in poolCounts:
    pname = poolCounts[barcode]
    if pname not in poolCountVal1: continue
    dna, rna = poolCountVal1.pop(pname), poolCountVal2.pop(pname)
  elif barcode in variants or barcode in isWT:
    pname, dna, rna = fields[:3]
  else:
    continue
  selColumns = [columnAssignment[var] for var in variants[pname] if var in columnAssignment]
  sys.stdout.write("%s\t%s\t%s\t%s\n" % (pname, dna, rna, selColumnsToVector(selColumns, totalVarColumns)))
infile.close()
