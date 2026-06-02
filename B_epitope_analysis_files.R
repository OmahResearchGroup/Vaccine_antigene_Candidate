#------ Clean Protein Alignment then upload to https://services.healthtech.dtu.dk/services/BepiPred-3.0 ----#

library(Biostrings)
library(stringr)

# 1) Read aligned amino-acid sequences (same width; includes '-' and 'X')
setwd("PfAMA1_PfCelTOS_Alignments")

aa <- readAAStringSet("B_epitopes_unique_PfCelTOS.fa")

# 2) Pick  reference ID 
ref_id <- names(aa)[1]  
stopifnot(ref_id %in% names(aa))
ref <- aa[[ref_id]]

# Helper: convert AAStringSet (aligned) to a character matrix (seqs x columns)
to_char_matrix <- function(x) {
  chars <- strsplit(as.character(x), split = "")
  do.call(rbind, chars)
}
mat <- to_char_matrix(aa)
rownames(mat) <- names(aa)
ref_row <- mat[ref_id, ]

# 3) Impute isolated 'X' from reference (only where ref is a standard AA)
std_aa <- c("A","C","D","E","F","G","H","I","K","L","M","N","P","Q","R","S","T","V","W","Y")
for (i in seq_len(nrow(mat))) {
  xi <- mat[i, ] == "X"
  # replace X with reference AA if ref is standard at that column
  repl <- xi & (ref_row %in% std_aa)
  mat[i, repl] <- ref_row[repl]
}

# 4)  flag sequences still containing too many Xs after imputation
x_prop <- rowSums(mat == "X") / ncol(mat)
keep <- x_prop <= 0.05   # keep sequences with <=5% unknowns (tune as needed)

# 5) Build UNGAPPED sequences for epitope tools (remove '-')
to_aa_string <- function(vec) {
  AAString(paste(vec[vec != "-"], collapse = ""))
}

clean_AA <- AAStringSet(lapply(seq_len(nrow(mat)), function(i) to_aa_string(mat[i, ])))
names(clean_AA) <- rownames(mat)

# 6)Drop poor-quality sequences (too many X)
clean_AA_filt <- clean_AA[keep]

# 7) Write out for epitope tools
writeXStringSet(clean_AA_filt, "proteins_for_bcell_epitope_prediction.fasta")





## Extract results and visualize

# ==============================================================
# including the reference, including the residue combination, Average epitope plot overlayed not side by side
# =============================================================
library(ggplot2)
library(dplyr)

setwd("Bcell_epitopes_pred/")
files <- list.files(path = "bepipred_output_csvs", pattern = "\\.csv$", full.names = TRUE)

# ---- Step 2: Read all files and combine into one data frame ----
bepipred_files_wRef <- files %>%
  map_dfr(~ {
    df <- read.csv(.x)
    #  store filename as a temporary column
    df$SourceFile <- basename(.x)
    df
  })

# ---- Step 3: Assign Antigen and State based on filename ----
bepi <- bepipred_files_wRef %>%
  mutate(
    Antigen = case_when(
      grepl("CelTORef", SourceFile, ignore.case = TRUE) ~ "PfCelTOS Ref",
      grepl("AMRef", SourceFile, ignore.case = TRUE) ~ "PfAMA Ref",
      grepl("AMA1", SourceFile, ignore.case = TRUE) ~ "PfAMA1",
      grepl("CelTOS", SourceFile, ignore.case = TRUE) ~ "PfCelTOS",
      TRUE ~ "Unknown"
    ),
    State = case_when(
      grepl("EB", SourceFile, ignore.case = TRUE) ~ "Ebonyi",
      grepl("CR", SourceFile, ignore.case = TRUE) ~ "Cross River",
      Antigen %in% c("PfAMA Ref", "PfCelTOS Ref") ~ "Reference",
      TRUE ~ "Other"
    )
  )


threshold <- 0.1512

# ---- Function to extract epitope regions ----
get_epitope_regions <- function(df, threshold = 0.5) {
  df <- df %>%
    mutate(pos = row_number(),
           is_epitope = BepiPred.3.0.linear.epitope.score > threshold)
  
  rle_df <- rle(df$is_epitope)
  ends <- cumsum(rle_df$lengths)
  starts <- ends - rle_df$lengths + 1
  
  regions <- data.frame(
    start = starts,
    end = ends,
    is_epitope = rle_df$values
  )
  
  regions <- regions %>%
    filter(is_epitope) %>%
    mutate(
      Length = end - start + 1,
      Mean_Score = map2_dbl(start, end, ~ mean(df$BepiPred.3.0.linear.epitope.score[.x:.y], na.rm = TRUE)),
      Residues = map2_chr(start, end, ~ paste0(df$Residue[.x:.y], collapse = ""))
    ) %>%
    select(Start = start, End = end, Length, Mean_Score, Residues)
  
  return(regions)
}


# ---- Apply the function to all accessions ----
epitope_table <- bepi %>%
  group_split(Accession) %>%
  map_dfr(function(df) {
    acc <- unique(df$Accession)
    state <- unique(df$State)
    antigen <- unique(df$Antigen)
    regions <- get_epitope_regions(df, threshold)
    
    if (nrow(regions) == 0) return(NULL)
    
    regions %>%
      mutate(
        Accession = acc,
        State = state,
        Antigen = antigen,
        Epitope_ID = paste0("E", seq_len(n()))
      ) %>%
      select(Antigen, Accession, Epitope_ID, Start, End, Length, Mean_Score, Residues, State)
  })

epitope_table_global <- epitope_table %>%
  arrange(Antigen, Start) %>%                    
  group_by(Antigen, Residues) %>%               # group by antigen and epitope sequence
  mutate(Epitope_ID_Global = paste0("E", cur_group_id())) %>% 
  ungroup()

#  reorder columns
epitope_table_global <- epitope_table_global %>%
  select(Antigen, Accession, Epitope_ID_Global, Start, End, Length, Mean_Score, Residues, State)

# Save to CSV
write.csv(epitope_table_global, "bepipred_epitope_summary_globalID.csv", row.names = FALSE)



# Step 3: Visualize the results
# Create a position column explicitly before plotting:
bepi_plot <- bepi %>%
  group_by(Accession) %>%
  mutate(Residue_Index = row_number()) %>%
  ungroup()

# Define colors, add ref color
pop_colors <- c(
  "Ebonyi" = "#1F77B4FF",
  "Cross River" = "#FF7F0EFF",
  "Reference" = "red"
)


# Plot example for PfAMA1 + reference
ggplot(bepi_plot %>% filter(Antigen %in% c("PfAMA1", "PfAMA Ref")),
       aes(x = Residue_Index,
           y = BepiPred.3.0.linear.epitope.score,
           group = Accession,
           color = State)) +
  geom_line(alpha = 0.9, linewidth = 0.8) +
  geom_hline(yintercept = threshold, linetype = "dashed", color = "red") +
  scale_color_manual(values = pop_colors) +
  theme_bw(base_size = 14) +
  labs(
    title = "PfAMA1 Predicted B-cell Epitopes with Reference",
    x = "Residue Position",
    y = "BepiPred-3.0 Linear Epitope Score"
  )

# PfCelTOS

ggplot(bepi_plot %>% filter(Antigen %in% c("PfCelTOS", "PfCelTOS Ref")),
       aes(x = Residue_Index,
           y = BepiPred.3.0.linear.epitope.score,
           group = Accession,
           color = State)) +
  geom_line(alpha = 0.9, linewidth = 0.8) +
  geom_hline(yintercept = threshold, linetype = "dashed", color = "red") +
  scale_color_manual(values = pop_colors) +
  theme_bw(base_size = 14) +
  labs(
    title = "PfCelTOS Predicted B-cell Epitopes with Reference",
    x = "Residue Position",
    y = "BepiPred-3.0 Linear Epitope Score"
  )




