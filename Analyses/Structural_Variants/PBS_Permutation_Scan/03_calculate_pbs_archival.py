# Original archival PBS script by Riccardo Rossi

#!/usr/bin/env python3

#usage: ./calculate_pbs.py
### in the folder pbs_files there will be all the pbs files containing the value for each population and replicate (rep and pop in file name)
### in the folder files_for_stats there will be a file per population
### each file contains all the pbs values for all the variants for the replicates of that pop

import subprocess
from itertools import combinations
import math
import sys

subprocess.run('mkdir pbs_files', shell = True) # creating a folder for the pbs files
subprocess.run('ls fst_files > fst_file_list.txt', shell = True) # creating a file containing all file names

pops = list()
numbers = list()

for line in open('fst_file_list.txt', 'r'): # reading all the file names
    line = line.replace('\n', '')
    if line.endswith('fst'): # avoiding the logs
        line = line.split('_')  # n_pop1_pop2.weir.fst
                            # [0] is n
                            # [1] is pop1
                            # [2] is pop2 but with .weir.fst
        if line[1] not in pops:
            pops.append(line[1]) # if the population1 is not in the list, it adds it
        pop2 = line[2].split('.')[0] # take off the .weir.fst
        if pop2 not in pops:
            pops.append(pop2)
        if line[0]  not in numbers:
            numbers.append(line[0]) # if the n is not in the list, it adds it

pops_pairs = [[a, b] for a, b in combinations(pops, 2)] # creating a list of list containing all possible unsorted couples
                                                        # e.g. with a,b,c as pops:
                                                        # [[a,b],[a,c],[b,c]]
                                                        # the pops order will be the same as in the inputs since it is alphabetical
couples_counter = 0
united_pairs = list()
for p in pops_pairs:
    couples_counter += 1 # counting the couples. it will be useful for later
    p = '_'.join(p) 
    united_pairs.append(p) # created a list with the couples saved as pop1_pop2, pop1_pop3, pop2_pop3
for n in numbers:
    fst_dict = {}   # emptying the dict for every randomizing event
    pbs_dict = {}
    for c in united_pairs:  
        fst_file = f'fst_files/{n}_{c}.weir.fst' # opening every file and saving the file of the same n in the fst_dict
        for line in open(fst_file, 'r'):
            if not line.startswith('CHROM'):
                line = line.replace('\n', '').split('\t')   # line[0] is the chrom
                                                            # line[1] is the var position
                                                            # line[2] is the fst value
                line[2] = float(line[2]) # line[2] was string due to \n
                if line[2] < 0:
                    line[2] = 0
                var_id = line[0] + ';' + line[1]    # unique var id with chrom_pos
                if var_id not in fst_dict:    # checking if var_id is present as key
                    fst_dict[var_id] = []   # if the var_id is absent, creates the element as a list
                fst_for_pair = c + ';' + str(line[2])
                fst_dict[var_id].append(fst_for_pair)    # dict has as key var_chrom;var_pos, as element [pop1_pop2;fst, pop1_pop3;fst2...]
        ### pbs calculus ###
    for var in fst_dict: # for every var in the fst dict
        for pop in pops:    # for all the populations
            summ = 0
            for fst in fst_dict[var]: # for every element of the list containing the fsts for each var
                if pop in fst: # check if the considered pop is in the fst computation
                    pops_value = fst.replace('\n', '').split(';') # recrating pop_couple fst_value separated
                    fst_value = float(pops_value[1])   
                    T = - math.log10(1 - fst_value)
                    summ += T
                if pop not in fst:
                    pops_value = fst.replace('\n', '').split(';') # recrating pop_couple fst_value separated
                    fst_value = float(pops_value[1])
                    T = - math.log10(1 - fst_value)
                    summ -= T   # pbs numerator
        
            pbs_v = summ/(couples_counter - 1)  # pbs value
            if var not in pbs_dict:
                pbs_dict[var] = []  # as before with fst
            pbs_pop_v = pop + ';' + str(pbs_v)
            pbs_dict[var].append(pbs_pop_v) # the dict will have var_chrom;var_pos as keys, 
                                            # as arguments a list with as element [pop1;pbs1, pop2;pbs2...]
            
    for pop in pops: # creating a pbs_file for each pop
        pbs_f_name = f'pbs_files/{n}_{pop}_pbs.tsv'
        with open(pbs_f_name, 'w+') as pbs_f:   # creating and writing a new file for each n and each pop in pbs_files directory
            pbs_f.write('CHROM\tPOS\tPBS_value\n')    # header
            for var in pbs_dict:    # all the dict
                for pbs_pop_v in pbs_dict[var]: # for every pop1;pbs1 ...
                    if pop in pbs_pop_v:
                        var = var.split(';')    # var[0] is chrom
                                             # var[1] is pos
                        pbs_v = pbs_pop_v.split(';')[1]
                        pbs_f.write(f'{var[0]}\t{var[1]}\t{pbs_v}\n')

### creating the files usable later for the stats

subprocess.run('mkdir file_x_stats', shell = True)
for pop in pops:    # for every population
    file_p_name = f'{pop}_values.txt'
    with open(f'file_x_stats/{file_p_name}', 'w') as file_pop: # new file for the stats
        for n in numbers:   # get all the files of the pbs
            file_pbs_n = f'pbs_files/{n}_{pop}_pbs.tsv'
            with open(file_pbs_n, 'r') as file_pbs:
                for line in file_pbs: # reading all the pbs_files
                    if not line.startswith('CHROM'):
                        line = line.replace('\n', '').split('\t')   # line[0] is chrom
                                                                    # line[1] is pos
                                                                    # line[2] is pbs value
                        file_pop.write(f'{line[2]}\n')
