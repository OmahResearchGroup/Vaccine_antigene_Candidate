
library(adegenet)
library(ape)        
library(dplyr)
library(ggplot2)
library(ggrepel)
library(RColorBrewer)


# 1️⃣ Load alignment
seqs <- read.dna("Popgenome/LD_test/PfCelTOS_refgap_remove_alignment.fa", format = "fasta")

# 2️⃣ Extract population labels
pop_labels <- ifelse(grepl("^EB", rownames(seqs)), "Ebonyi",
                     ifelse(grepl("^CR", rownames(seqs)), "CrossRiver", "Other"))

# 3️⃣ Convert to genind (haploid)
gen <- DNAbin2genind(seqs)
pop(gen) <- as.factor(pop_labels)

# 4️⃣ Convert genind to numeric matrix
tab_gen <- tab(gen, NA.method = "mean")  # temporarily fill NA with mean

# 5️⃣ Filter sites with too much missing data (>5%)
prop_na <- colSums(is.na(tab_gen)) / nrow(tab_gen)
tab_gen_filtered <- tab_gen[, prop_na < 0.05]

# Impute missing values with column mean
tab_gen_filtered[is.na(tab_gen_filtered)] <- apply(tab_gen_filtered, 2, function(x) mean(x, na.rm = TRUE))[col(tab_gen_filtered)]

pca_res <- dudi.pca(tab_gen_filtered, scannf = FALSE, nf = 4, scale = TRUE)

# 7️⃣ Extract PCA scores
scores <- as.data.frame(pca_res$li)
scores$pop <- pop(gen)

# 8️⃣ Choose colors
colours <- c("CrossRiver" = "darkorange", "Ebonyi" = "royalblue")


ggplot(scores, aes(x = Axis1, y = Axis2, color = pop)) +
  geom_point(size = 3, alpha = 0.9) +
  stat_ellipse(aes(fill = pop), geom = "polygon", alpha = 0.2, color = NA, level = 0.99) +
  #geom_text_repel(aes(label = rownames(scores)), size = 3, max.overlaps = 10) +
  theme_minimal(base_size = 14) +
  labs(
    title = "PCA of PfCelTOS",
    x = sprintf("PC1 (%.2f%%)", 100 * pca_res$eig[1] / sum(pca_res$eig)),
    y = sprintf("PC2 (%.2f%%)", 100 * pca_res$eig[2] / sum(pca_res$eig))
  ) +
  scale_color_manual(values = colours, name = "Population") +   
  scale_fill_manual(values = colours, name = "Population") +    
  theme(legend.position = "right")


