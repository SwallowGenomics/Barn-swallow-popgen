# Compute pairwise VCFtools Weir & Cockerham FST across observed ('True') and 999 permuted assignments (Riccardo Rossi)

#!/usr/bin/env python3

# usage: python3 calculating_fst_n_times.py file.vcf(.gz)
import sys
import subprocess
from itertools import combinations

pops = []
numbers = []

subprocess.run('mkdir fst_files', shell = True) # creating a folder for the vcftools outputs
subprocess.run('ls pop_files > subset_file_list.txt', shell = True) # creating a file containing all file names
for line in open('subset_file_list.txt', 'r'): # reading all the file names
    line = line.split('_')  # file name is subset_pop_n.txt
                            # [0] is 'subset_'
                            # [1] is pop
                            # [2] is n of the replicate but as n.txt
    if line[1] not in pops:
        pops.append(line[1]) # if the population is not in the list, it adds it
    n = line[2].split('.')[0] # take off the .txt from n
    if n not in numbers: 
        numbers.append(n) # if the n is not in the list, it adds it

pops_pairs = [[a, b] for a, b in combinations(pops, 2)] # creating a list of list containing all possible unsorted couples
                                                        # e.g. with a,b,c as pops:
                                                        # [[a,b],[a,c],[b,c]]
for n in numbers: # for each randomization
    for couple in pops_pairs: # for each couple
        file1 = f'pop_files/subset_{couple[0]}_{n}.txt' # creating the first input file name
        file2 = f'pop_files/subset_{couple[1]}_{n}.txt' # creating the second input file name
        output = f'fst_files/{n}_{couple[0]}_{couple[1]}' # creating the output file name, indicating the 2 pops and the n
        if str(sys.argv[1]).endswith('.gz'): # two different command lines for vcftools if vcf gunzipped or not
            subprocess.run(f'vcftools --gzvcf {sys.argv[1]} --weir-fst-pop {file1} --weir-fst-pop {file2} --out {output}', shell = True)
        elif str(sys.argv[1]).endswith('.vcf'):
            subprocess.run(f'vcftools --vcf {sys.argv[1]} --weir-fst-pop {file1} --weir-fst-pop {file2} --out {output}', shell = True)
        else: 
            print('Err: input file name is not ending with .vcf or .gz')
