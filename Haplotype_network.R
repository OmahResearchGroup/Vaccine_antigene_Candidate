# Load libraries
#library(ape)
#library(pegas)
#library(igraph)
#library(Biostrings)
#library(dplyr)
#library(RColorBrewer)
#library(plotrix)


# STEP 1: Load and clean sequences
setwd("Popgenome/LD_test/")

seq_file <- "PfAMA1_refgap_remove_alignment.fa"
seqs <- read.dna(seq_file, format = "fasta")
rownames(seqs) <- gsub(" .*", "", rownames(seqs))  # Clean headers
seqs_str <- DNAStringSet(apply(as.character(seqs), 1, paste0, collapse = ""))
names(seqs_str) <- rownames(seqs)

# Extract populations from sequence names
seq_names <- names(seqs_str)
pop <- ifelse(grepl("^CR", seq_names), "Cross River",
              ifelse(grepl("^EB", seq_names), "Ebonyi", "Other"))
names(pop) <- seq_names

# STEP 2: Pairwise distance and adjacency
dist_mat <- dist.dna(seqs, model = "raw", pairwise.deletion = TRUE)
threshold <- 0.03
adj <- as.matrix(dist_mat) <= threshold
diag(adj) <- 0
g_raw <- graph_from_adjacency_matrix(adj, mode = "undirected")

# STEP 3: Clustering
clusters <- igraph::components(g_raw)$membership
names(clusters) <- names(seqs_str)
seqs_by_cluster <- split(names(clusters), clusters)

# STEP 4: Build consensus per cluster
consensus_seqs <- lapply(seqs_by_cluster, function(ids) consensusString(seqs_str[ids], ambiguityMap = "N"))
haplotypes <- DNAStringSet(unlist(consensus_seqs))
names(haplotypes) <- paste0("Hap", names(seqs_by_cluster))
writeXStringSet(haplotypes, filepath = "PfAMA1_haplotype_consensus.fasta")

# STEP 5: Convert for PopART (.phy export)
haplo_aln <- as.DNAbin(do.call(rbind, strsplit(as.character(haplotypes), "")))
rownames(haplo_aln) <- names(haplotypes)
write.dna(haplo_aln, file = "PfAMA1_haplotypes.phy", format = "sequential", nbcol = -1, colsep = "")

# STEP 6: Graph of haplotypes (distance between consensuses)
dist_matrix <- dist.dna(haplo_aln, model = "raw")
threshold <- 0.08
adj_mat <- as.matrix(dist_matrix) <= threshold
diag(adj_mat) <- 0

g <- graph_from_adjacency_matrix(adj_mat, mode = "undirected")
V(g)$name <- names(haplotypes)  # Ensure vertex names are correct

# STEP 7: Assign populations to clusters
# Create a dataframe linking sample -> cluster -> population
cluster_df <- data.frame(
  SampleID = names(clusters),
  Cluster = clusters,
  stringsAsFactors = FALSE
)
cluster_df$Population <- pop[cluster_df$SampleID]

# Summarize population counts per haplotype
hap_pop_counts <- cluster_df %>%
  group_by(Cluster, Population) %>%
  tally() %>%
  ungroup()
hap_pop_counts$HapName <- paste0("Hap", hap_pop_counts$Cluster)
hap_population_list <- split(hap_pop_counts, hap_pop_counts$HapName)

# STEP 8: Colors for populations
all_pops <- sort(unique(pop))
pop_colors <- c(
  "Ebonyi" = "#1F77B4FF",       # deep blue
  "Cross River" = "#FF7F0EFF"  # bright orange
)
# STEP 9: Node sizes (frequency)
cluster_sizes <- sapply(seqs_by_cluster, length)
names(cluster_sizes) <- paste0("Hap", names(seqs_by_cluster))
V(g)$size <- sqrt(cluster_sizes[V(g)$name]) * 3  # Scale size nicely

# STEP 10: Function to resolve overlaps
resolve_overlaps <- function(coords, radii, max_iter = 100, tol = 1e-4, step = 0.01) {
  for (iter in 1:max_iter) {
    moved <- FALSE
    for (i in 1:(nrow(coords) - 1)) {
      for (j in (i + 1):nrow(coords)) {
        dx <- coords[i, 1] - coords[j, 1]
        dy <- coords[i, 2] - coords[j, 2]
        dist <- sqrt(dx^2 + dy^2)
        min_dist <- radii[i] + radii[j] + 0.02  # 0.02: padding
        
        if (dist < min_dist && dist > 0) {
          force <- (min_dist - dist) / dist * step
          fx <- dx * force
          fy <- dy * force
          
          coords[i, 1] <- coords[i, 1] + fx
          coords[i, 2] <- coords[i, 2] + fy
          coords[j, 1] <- coords[j, 1] - fx
          coords[j, 2] <- coords[j, 2] - fy
          
          moved <- TRUE
        }
      }
    }
    if (!moved) break
  }
  coords
}

# STEP 11: Layout
layout_coords <- layout_with_fr(g)
node_radii <- sapply(V(g)$name, function(hap) {0.04 + sqrt(cluster_sizes[hap]) / 20})
layout_coords <- resolve_overlaps(layout_coords, node_radii)

# STEP 12: Plot
par(mar = c(1, 1, 3, 1))
par(pty = "s")

plot(NA, xlim = range(layout_coords[,1]), ylim = range(layout_coords[,2]),
     type = "n", xlab = "", ylab = "", axes = FALSE,
     main = "PfAMA1 Haplotype Network (Pie = Population, Size = Frequency)")

# Draw edges
edges <- as_edgelist(g)
for (i in 1:nrow(edges)) {
  ends <- layout_coords[match(edges[i, ], V(g)$name), ]
  segments(ends[1,1], ends[1,2], ends[2,1], ends[2,2], col = "grey")
}

# Draw pies and add labels
for (i in seq_along(V(g))) {
  hap <- V(g)$name[i]
  center <- layout_coords[i, ]
  radius <- node_radii[i]
  
  # Draw pie
  if (hap %in% names(hap_population_list)) {
    counts <- hap_population_list[[hap]]
    slices <- as.numeric(counts$n)
    pops <- counts$Population
    slice_colors <- pop_colors[pops]
    slice_colors[is.na(slice_colors)] <- "grey"
    
    floating.pie(xpos = center[1], ypos = center[2],
                 x = slices, col = as.character(slice_colors), radius = radius)
  } else {
    floating.pie(center[1], center[2], x = 1, col = "gray", radius = radius)
  }
  
  # Add label showing haplotype name and number of sequences
  hap_size <- cluster_sizes[hap]
  
  # Offset distance for label placement
  offset_factor <- 1.5   # increase to move labels farther away
  
  # Compute label position (slightly outside the pie)
  angle <- i / length(V(g)) * 2 * pi   # evenly spaced direction per node
  label_x <- center[1] + cos(angle) * radius * offset_factor
  label_y <- center[2] + sin(angle) * radius * offset_factor
  
  # Draw connector line from node to label
  segments(center[1], center[2], label_x, label_y, col = "grey40", lwd = 0.6)
  
  # Add the label beside the pie
  text(label_x, label_y,
       #labels = paste0(hap, "\n(n=", hap_size, ")"),
       #labels = paste0("(n=", hap_size, ")"),
       #labels = paste0(hap),
       cex = 0.6, font = 2, col = "black")
  
}

legend("topright", legend = names(pop_colors),
       fill = as.character(pop_colors),
       cex = 0.8, border = NA, bty = "n")















## -----------PfCelTOS------------
# STEP 1: Load and clean sequences
setwd("Popgenome/LD_test/")

seq_file <- "PfCelTOS_refgap_remove_alignment.fa"
seqs <- read.dna(seq_file, format = "fasta")
rownames(seqs) <- gsub(" .*", "", rownames(seqs))  # Clean headers
seqs_str <- DNAStringSet(apply(as.character(seqs), 1, paste0, collapse = ""))
names(seqs_str) <- rownames(seqs)

# Extract populations from sequence names
seq_names <- names(seqs_str)
pop <- ifelse(grepl("^CR", seq_names), "Cross River",
              ifelse(grepl("^EB", seq_names), "Ebonyi", "Other"))
names(pop) <- seq_names

# STEP 2: Pairwise distance and adjacency
dist_mat <- dist.dna(seqs, model = "raw", pairwise.deletion = TRUE)
threshold <- 0.01
adj <- as.matrix(dist_mat) <= threshold
diag(adj) <- 0
g_raw <- graph_from_adjacency_matrix(adj, mode = "undirected")

# STEP 3: Clustering
clusters <- igraph::components(g_raw)$membership
names(clusters) <- names(seqs_str)
seqs_by_cluster <- split(names(clusters), clusters)

# STEP 4: Build consensus per cluster
consensus_seqs <- lapply(seqs_by_cluster, function(ids) consensusString(seqs_str[ids], ambiguityMap = "N"))
haplotypes <- DNAStringSet(unlist(consensus_seqs))
names(haplotypes) <- paste0("Hap", names(seqs_by_cluster))
writeXStringSet(haplotypes, filepath = "PfCelTOS_haplotype_consensus.fasta")

# STEP 5: Convert for PopART (.phy export)
haplo_aln <- as.DNAbin(do.call(rbind, strsplit(as.character(haplotypes), "")))
rownames(haplo_aln) <- names(haplotypes)
write.dna(haplo_aln, file = "PfCelTOS_haplotypes.phy", format = "sequential", nbcol = -1, colsep = "")

# STEP 6: Graph of haplotypes (distance between consensuses)
dist_matrix <- dist.dna(haplo_aln, model = "raw")
threshold <- 0.05
adj_mat <- as.matrix(dist_matrix) <= threshold
diag(adj_mat) <- 0

g <- graph_from_adjacency_matrix(adj_mat, mode = "undirected")
V(g)$name <- names(haplotypes)  # Ensure vertex names are correct

# STEP 7: Assign populations to clusters
# Create a dataframe linking sample -> cluster -> population
cluster_df <- data.frame(
  SampleID = names(clusters),
  Cluster = clusters,
  stringsAsFactors = FALSE
)
cluster_df$Population <- pop[cluster_df$SampleID]

# Summarize population counts per haplotype
hap_pop_counts <- cluster_df %>%
  group_by(Cluster, Population) %>%
  tally() %>%
  ungroup()
hap_pop_counts$HapName <- paste0("Hap", hap_pop_counts$Cluster)
hap_population_list <- split(hap_pop_counts, hap_pop_counts$HapName)

# STEP 8: Colors for populations
all_pops <- sort(unique(pop))
pop_colors <- c(
  "Ebonyi" = "#1F77B4FF",       # deep blue
  "Cross River" = "#FF7F0EFF"  # bright orange
)

# STEP 9: Node sizes (frequency)
cluster_sizes <- sapply(seqs_by_cluster, length)
names(cluster_sizes) <- paste0("Hap", names(seqs_by_cluster))
V(g)$size <- sqrt(cluster_sizes[V(g)$name]) * 1  # Scale size nicely

# STEP 10: Function to resolve overlaps
resolve_overlaps <- function(coords, radii, max_iter = 100, tol = 1e-4, step = 0.01) {
  for (iter in 1:max_iter) {
    moved <- FALSE
    for (i in 1:(nrow(coords) - 1)) {
      for (j in (i + 1):nrow(coords)) {
        dx <- coords[i, 1] - coords[j, 1]
        dy <- coords[i, 2] - coords[j, 2]
        dist <- sqrt(dx^2 + dy^2)
        min_dist <- radii[i] + radii[j] + 0.02  # 0.02: padding
        
        if (dist < min_dist && dist > 0) {
          force <- (min_dist - dist) / dist * step
          fx <- dx * force
          fy <- dy * force
          
          coords[i, 1] <- coords[i, 1] + fx
          coords[i, 2] <- coords[i, 2] + fy
          coords[j, 1] <- coords[j, 1] - fx
          coords[j, 2] <- coords[j, 2] - fy
          
          moved <- TRUE
        }
      }
    }
    if (!moved) break
  }
  coords
}

# STEP 11: Layout
layout_coords <- layout_with_fr(g)
node_radii <- sapply(V(g)$name, function(hap) {0.04 + sqrt(cluster_sizes[hap]) / 25})
layout_coords <- resolve_overlaps(layout_coords, node_radii)

# STEP 12: Plot
par(mar = c(1, 1, 3, 1))
par(pty = "s")

plot(NA, xlim = range(layout_coords[,1]), ylim = range(layout_coords[,2]),
     type = "n", xlab = "", ylab = "", axes = FALSE,
     main = "PfCelTOS Haplotype Network (Pie = Population, Size = Frequency)")

# Draw edges
edges <- as_edgelist(g)
for (i in 1:nrow(edges)) {
  ends <- layout_coords[match(edges[i, ], V(g)$name), ]
  segments(ends[1,1], ends[1,2], ends[2,1], ends[2,2], col = "grey")
}

# Draw pies and add labels
for (i in seq_along(V(g))) {
  hap <- V(g)$name[i]
  center <- layout_coords[i, ]
  radius <- node_radii[i]
  
  # Draw pie
  if (hap %in% names(hap_population_list)) {
    counts <- hap_population_list[[hap]]
    slices <- as.numeric(counts$n)
    pops <- counts$Population
    slice_colors <- pop_colors[pops]
    slice_colors[is.na(slice_colors)] <- "grey"
    
    floating.pie(xpos = center[1], ypos = center[2],
                 x = slices, col = as.character(slice_colors), radius = radius)
  } else {
    floating.pie(center[1], center[2], x = 1, col = "gray", radius = radius)
  }
  
  ## Add label showing haplotype name and number of sequences
  hap_size <- cluster_sizes[hap]
  
  ## Offset distance for label placement
  offset_factor <- 1   # increase to move labels farther away
  
  ## Compute label position (slightly outside the pie)
  angle <- i / length(V(g)) * 2 * pi   # evenly spaced direction per node
  label_x <- center[1] + cos(angle) * radius * offset_factor
  label_y <- center[2] + sin(angle) * radius * offset_factor
  
  ## Draw connector line from node to label
  #segments(center[1], center[2], label_x, label_y, col = "grey40", lwd = 0.6)
  
  ## Add the label beside the pie
  #text(label_x, label_y,
       #labels = paste0(hap, "\n(n=", hap_size, ")"),
       #labels = paste0("(n=", hap_size, ")"),
       # labels = paste0(hap),
       #cex = 0.6, font = 2, col = "black")
  
} 

legend("topright", legend = names(pop_colors),
       fill = as.character(pop_colors),
       cex = 0.8, border = NA, bty = "n")
