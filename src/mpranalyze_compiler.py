# Modified in the ziczhang/MPRAflow maintenance fork.
#contributed by Tal Ashuach

import csv
import re
import sys
from collections import defaultdict

annot_pattern = re.compile(r"^([DR]NA).*\(condition (.*), replicate (.*)\)$")


# Step 1: Extract the fraction, condition and replicate from a count column name.
def get_annot(head):
	m = annot_pattern.match(head)
	if m is not None:
		return m.group(1,2,3)
	raise ValueError(f'Invalid count column {head!r}')


# Step 2: Write per-CRE counts and sample annotations using the input headers.
def parse(in_path):
	with open(in_path, newline='') as infile:
		rows = csv.reader(infile, delimiter='\t')
		header = next(rows)
		## parse header
		header_annot = [get_annot(h) for h in header[3:]]
		dna_annot = [h for h in header_annot if h[0] == 'DNA']
		rna_annot = [h for h in header_annot if h[0] == 'RNA']
		n_dna_obs = len(dna_annot)
		n_rna_obs = len(rna_annot)
		dna_cols = [i for i, h in enumerate(header_annot, 3) if h[0] == 'DNA']
		rna_cols = [i for i, h in enumerate(header_annot, 3) if h[0] == 'RNA']

		rna_dict = defaultdict(list)
		dna_dict = defaultdict(list)
		##
		for l in rows:
			if len(l) != len(header):
				raise ValueError(f'Line {rows.line_num} has {len(l)} columns, expected {len(header)}')
			seq_id = l[0]
			if seq_id == 'no_BC':
				continue

			## add DNA counts to dictionary
			dna_dict[seq_id].append([l[i] or 'NA' for i in dna_cols])

			## add RNA counts to dictionary
			rna_dict[seq_id].append([l[i] or 'NA' for i in rna_cols])

	n_bc = max(map(len, rna_dict.values()), default=0)

	## write output DNA annotations
	dna_colnames = []
	with open('dna_annot.tsv', 'w') as ofile:
		ofile.write('\t'.join(["sample", "type", "condition", "replicate", "barcode"]) + '\n')
		for i in range(1, n_bc + 1):
			for x in dna_annot:
				sample_name = '_'.join(list(x) + [str(i)])
				dna_colnames.append(sample_name)
				ofile.write('\t'.join([sample_name] + list(x) + [str(i)]) + '\n')

	## write output DNA counts
	with open('dna_counts.tsv', 'w') as ofile:
		ofile.write('\t'.join(['seq_id'] + dna_colnames) + '\n')
		for seq_id in dna_dict:
			ofile.write('\t'.join(
				[seq_id] + # sequence ID
				[count for bc in dna_dict[seq_id] for count in bc] + # flattened list of observations
				(['0'] * n_dna_obs * (n_bc - len(dna_dict[seq_id]))) # zero padding
				) + '\n')

	## write output RNA annotations
	rna_colnames = []
	with open( 'rna_annot.tsv', 'w') as ofile:
		ofile.write('\t'.join(["sample", "type", "condition", "replicate", "barcode"]) + '\n')
		for i in range(1, n_bc + 1):
			for x in rna_annot:
				sample_name = '_'.join(list(x) + [str(i)])
				rna_colnames.append(sample_name)
				ofile.write('\t'.join([sample_name] + list(x) + [str(i)]) + '\n')

	## write output RNA counts
	with open('rna_counts.tsv', 'w') as ofile:
		ofile.write('\t'.join(['seq_id'] + rna_colnames) + '\n')
		for seq_id in rna_dict:
			ofile.write('\t'.join(
				[seq_id] + # sequence ID
				[count for bc in rna_dict[seq_id] for count in bc] + # flattened list of observations
				(['0'] * n_rna_obs * (n_bc - len(rna_dict[seq_id]))) # zero padding
				) + '\n')

if __name__ == '__main__':
	parse(sys.argv[1])
