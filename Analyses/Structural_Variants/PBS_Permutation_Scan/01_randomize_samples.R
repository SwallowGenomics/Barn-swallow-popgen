# Generate 1 observed ('True') + 999 permuted population-assignment sample files (Riccardo Rossi)

#!/usr/bin/env Rscript

# usage: Rscript randomize_samples.R pop_file n_of_random

args <- commandArgs(trailingOnly = TRUE) # import sys

sam_lst <- read.table(args[1]) # opening the sample_pop file
sites <- unique(sam_lst$V2) # take all the different populations just ones
n <- 0 # counter for the while loop
dir_name <- 'pop_files' # directory name
dir.create(dir_name) # create the directory

while (n<as.numeric(args[2])) { # taking into account the number of times you want to randomize it
  if (n == 0) {
    n = 'True'
    for (s in sites) {
                subset_name <- paste0("subset_", s,'_', n)  # Constructing variable name dynamically
                assign(subset_name, subset(sam_lst, sam_lst$V2 == s)) # subset_popn variable now contains
                #                                                       random sample names
                file_name <- paste0(dir_name, '/', subset_name, ".txt") # creating the file name
                write.table(get(subset_name)[, 1], file = file_name, row.names = FALSE, col.names = FALSE, quote = FALSE)
                # writing the file containing random sample names without anything else
    }
   n = 1  
} else {
  	sam_lst$V2 <- sample(sam_lst$V2) # randomize each time the second column of the pop_file. it is the column with the pops

	for (s in sites) { #for each one of the different populations

 		subset_name <- paste0("subset_", s,'_', n)  # Constructing variable name dynamically
		assign(subset_name, subset(sam_lst, sam_lst$V2 == s)) # subset_popn variable now contains
		# 							random sample names
    		file_name <- paste0(dir_name, '/', subset_name, ".txt") # creating the file name
    		write.table(get(subset_name)[, 1], file = file_name, row.names = FALSE, col.names = FALSE, quote = FALSE)
		# writing the file containing random sample names without anything else
  }
	n = n + 1 } # adding one to the counter till it doesn't go over the number given by the user
}
