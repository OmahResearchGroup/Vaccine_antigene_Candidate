library(ape)
library(pegas)
library(adegenet)
library(reshape2)
library(pheatmap)
library(hierfstat)


# Pairwise Fst 
seqs <- read.dna("Popgenome/LD_test/PfCelTOS_refgap_remove_alignment.fa", format = "fasta")

# Extract country directly from rownames in sequences
header_parts <- strsplit(rownames(seqs), "\\|")
seq_ids <- trimws(sapply(header_parts, `[`, 1))
population <- sapply(strsplit(seq_ids, "_"), `[`, 1)

population <- ifelse(population == "CR", "Cross River",
                     ifelse(population == "EB", "Ebonyi", 
                            population))  

seqs_char <- as.character(seqs)
seqs_df <- as.data.frame(seqs_char)

gen <- df2genind(seqs_df, ploidy = 1, sep = "")

# Assign populations
pop(gen) <- as.factor(population)

# Convert to hierfstat format
gen_hierf <- genind2hierfstat(gen)

# FST
pairwise_fst <- pairwise.WCfst(gen_hierf)

# Clean matrix # Replace NA with 0 on the diagonal
pairwise_fst[is.na(pairwise_fst)] <- 0                     
pairwise_fst[pairwise_fst < 0] <- 0   

# Round and inspect
round(pairwise_fst, 4)



Nm <- (1 - pairwise_fst) / (4 * pairwise_fst)
print(Nm)














