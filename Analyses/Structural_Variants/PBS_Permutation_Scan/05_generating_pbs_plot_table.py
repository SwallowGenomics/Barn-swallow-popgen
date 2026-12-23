# Generate per-variant 99th-percentile annotated PBS table for R Manhattan plotting (Riccardo Rossi)

#!/usr/bin/env python3

# usage: ./script quantile_value file_x_stats/pop_pbs_x_variant pbs_files/True_pop_pbs.tsv reference.fasta.fai

import sys
import subprocess
import numpy as np

q_v = float(sys.argv[1])  #taking the choosen quantile value

pbs_stats = dict()
pbs_true = dict()

for line in open(sys.argv[2], 'r'): # opening the pop_pbs_x_variant.tsv file produced by distribution_x_site.py
    line = line.replace('\n', '').split('\t')
    pbs_stats[line[0]] = list()
    for ele in line:
        if not ele.startswith('N'):
            pbs_stats[line[0]].append(float(ele))   # the dict will be [var_id] as key = [pbs1, pbs2, pbs3...]
            
for line in open(sys.argv[3], 'r'): # opening the true_pop_pbs.tsv
    if not line.startswith('CHROM'): # skipping header
        line = line.replace('\n', '').split('\t')   # line[0] is var chrom
                                                    # line[1] is var pos
                                                    # line[2] is pbs_value
        var_id = f'{line[0]};{line[1]}'
        pbs_true[var_id] = line[2]

chroms = list()
cum_chrs = 0
dim_chrom = 0
color = 0
print('CHROM\tPOS\tCUMULATIVE_POSITION\tPBS_VALUE\tQUANTILE_V\tSIGNIFICATIVE\tCOLOR')
for line in open(sys.argv[4], 'r'): # opening the reference.fai
    line = line.split('\t')
    if line[0].startswith('NC'):    # only chrom, not contigs (for barn swallow chroms start with NC)
        if color == 1:  # i hate R and even adding the significative colomn i can't plot it as i wish
            color = 0   # so i create a column just for that
        else:
            color = 1
        mem_col = color # memorizing if it is 0 or 1. serves for when the variant will be significatint
        if line[0] not in chroms:
            chroms.append(line[0])
            cum_chrs += dim_chrom   # adding the previous chromosome length
            dim_chrom = int(line[1])    # taking the current chrom length
            for var in pbs_true:
                if line[0] in var:  # if we are in the current chrom
                    q = np.nanpercentile(pbs_stats[var], q_v) # choosen calculated quantile x var
                    pbs_value = float(pbs_true[var])
                    if pbs_value >= q:   # if the real value of pbs is above the q
                        spec = 1    # in the output there will be a column with 1 for that var
                        color = 2   # color will be 2 if significative
                    else:
                        spec = 0    # else, the same column will have 0 for that variant
                    if pbs_value <= 0:
                        pbs_value = 0 
                    pos = int(var.split(';')[1])
                    cum_pos = cum_chrs + pos
                    print(f'{line[0]}\t{pos}\t{cum_pos}\t{pbs_value}\t{q}\t{spec}\t{color}')
                    color = mem_col # comes back to the originale color
