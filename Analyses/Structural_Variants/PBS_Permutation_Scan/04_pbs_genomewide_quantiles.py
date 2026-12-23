# Compute genome-wide 99th and 99.9th empirical PBS quantiles across permutations (Riccardo Rossi)

#!/usr/bin/env python3

# usage: ./pbs_stats.py pop_name(as in the pop file) quantile_value(as float, but just the number. e.g.: 95% quantile is 95)
# example: ./pbs_stats.py ita 95

import sys
import numpy as np

pop = sys.argv[1] # takes the choosen population
q_v = float(sys.argv[2]) # takes the choosen quantile value
pop_file = f'file_x_stats/{pop}_values.txt'
values = []
for line in open(pop_file, 'r'): # reading all the file
    line = float(line.replace('\n', '')) # pbs value as float
    values.append(float(line))
av = np.nanmean(values)  # mean
med = np.nanmedian(values)  # median
sd = np.nanstd(values)  # standard deviation
q = np.nanpercentile(values, q_v) # choosen quantile
print(f'Mean:\n{av}')
print(f'Median:\n{med}')
print(f'Standard deviation:\n{sd}')
print(f'{q_v}% quantile:\n{q}')
