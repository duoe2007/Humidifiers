# ==============================================================================
# SCRIPT 2: DOWNSTREAM ANALYSIS & VISUALIZATION (Humidifiers Group)
# ==============================================================================

setwd("H:/My Drive/Classes/Cure Lab Fall 2026/dataset/by_groups/Humidifiers")

# ==============================================================================
# STEP 1: LOAD LIBRARIES & PHYLOSEQ OBJECT
# ==============================================================================
library(tidyverse) 
library(phyloseq)  
library(picante)   
library(microbiome) # Required for aggregate_rare() and plot_composition()

# Load the phyloseq object created in Script 1
in_dir <- "dada2_results_humidifiers"
hu_ps <- readRDS(file.path(in_dir, "humidifiers_phyloseq_obj.rds"))

# ------------------------------------------------------------------------------
# REORDER EXPERIMENTAL TreatmentS FOR PLOTTING
# ------------------------------------------------------------------------------
sample_data(hu_ps)$Treatment <- factor(
  sample_data(hu_ps)$Treatment, 
  levels = c("Initial", "NM", "LM", "HM")
)

cat("--- PHYLOSEQ DATASET SUMMARY ---\n")
print(hu_ps)
cat("\n")


# ==============================================================================
# STEP 2: SEQUENCING DEPTH EVALUATION BY Treatment
# ==============================================================================
hu_sample_counts <- sample_sums(hu_ps)

cat("--- SEQUENCING DEPTH SUMMARY ---\n")
cat("Min reads per sample:   ", min(hu_sample_counts), "\n")
cat("Median reads per sample:", median(hu_sample_counts), "\n")
cat("Mean reads per sample:  ", round(mean(hu_sample_counts), 2), "\n")
cat("Max reads per sample:   ", max(hu_sample_counts), "\n\n")

hu_df_seq_depth <- data.frame(
  Sample    = names(hu_sample_counts),
  Reads     = hu_sample_counts,
  Treatment = sample_data(hu_ps)$Treatment
)

# Plot using the custom factor order (Initial, A, B, C)
hu_p_depth <- ggplot(hu_df_seq_depth, aes(x = Treatment, y = Reads, fill = Treatment)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, color = "black") +
  geom_jitter(width = 0.12, size = 2.5, alpha = 0.75) +
  labs(
    title    = "Sequencing Depth Variation Across Treatments",
    subtitle = "Post-QC sequence read yield per experimental Treatment",
    x        = "Treatment",
    y        = "Total Read Count per Sample"
  ) +
  theme_bw() +
  theme(legend.position = "none")

print(hu_p_depth)


# ==============================================================================
# STEP 3: ALPHA DIVERSITY (Rarefied to Equal Sequencing Depth)
# ==============================================================================
set.seed(42)
hu_ps_rare <- rarefy_even_depth(hu_ps, rngseed = 42, verbose = FALSE)

hu_alpha_standard <- suppressWarnings(
  estimate_richness(hu_ps_rare, measures = c("Observed", "Shannon"))
)

hu_otu_matrix <- as(otu_table(hu_ps_rare), "matrix")
if (taxa_are_rows(hu_ps_rare)) {
  hu_otu_matrix <- t(hu_otu_matrix)
}

hu_faith_pd <- pd(hu_otu_matrix, phy_tree(hu_ps_rare), include.root = TRUE)

hu_alpha_diversity_summary <- hu_alpha_standard %>%
  mutate(
    Faith_PD  = hu_faith_pd$PD,
    Treatment = sample_data(hu_ps_rare)$Treatment
  )

cat("--- ALPHA DIVERSITY METRICS TABLE (RAREFIED) ---\n")
print(hu_alpha_diversity_summary)
cat("\n")

hu_df_alpha_long <- hu_alpha_diversity_summary %>%
  rownames_to_column(var = "Sample") %>%
  pivot_longer(
    cols      = c("Observed", "Shannon", "Faith_PD"),
    names_to  = "Metric",
    values_to = "Value"
  )

# Ensure Treatment is leveled in the melted dataframe
hu_df_alpha_long$Treatment <- factor(
  hu_df_alpha_long$Treatment, 
  levels = c("Initial", "NM", "LM", "HM")
)

hu_p_alpha <- ggplot(hu_df_alpha_long, aes(x = Treatment, y = Value, fill = Treatment)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.75, color = "black") +
  geom_jitter(width = 0.15, size = 2.5, alpha = 0.85) +
  facet_wrap(~ Metric, scales = "free_y") +
  theme_bw() +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 10),
    legend.position = "none",
    strip.text      = element_text(face = "bold", size = 11)
  ) +
  labs(
    title    = "Alpha Diversity Metrics Across Treatments",
    subtitle = "Richness (Observed), Evenness/Diversity (Shannon), and Phylogenetic Diversity (Faith's PD)",
    x        = "Treatment",
    y        = "Metric Score"
  )

print(hu_p_alpha)


# ==============================================================================
# STEP 4: BETA DIVERSITY (PCoA on Relative Abundance Bray-Curtis)
# ==============================================================================
hu_ps_rel <- transform_sample_counts(hu_ps, function(x) x / sum(x))

hu_dist_bray <- phyloseq::distance(hu_ps_rel, method = "bray")
hu_ordination_bray <- ordinate(hu_ps_rel, method = "PCoA", distance = hu_dist_bray)

hu_p_beta <- plot_ordination(hu_ps_rel, hu_ordination_bray, color = "Treatment") +
  geom_point(size = 4.5, alpha = 0.85) +
  stat_ellipse(type = "t", linetype = 2, alpha = 0.5) +
  theme_bw() +
  labs(
    title    = "Beta Diversity: PCoA of Bray-Curtis Dissimilarity",
    subtitle = "Computed on relative abundance profiles across Treatments",
    color    = "Treatment"
  ) +
  theme(
    plot.title   = element_text(size = 12, face = "bold"),
    legend.title = element_text(face = "bold")
  )

print(hu_p_beta)

# ==============================================================================
# STEP 5: TAXONOMIC COMPOSITION PLOTS (Phylum, Order, Family)
# ==============================================================================

# Transform counts to relative abundance once to use for all three plots
hu_ps_rel <- transform_sample_counts(hu_ps, function(x) x / sum(x))

# ------------------------------------------------------------------------------
# 1. PHYLUM LEVEL PLOT (5% Threshold)
# ------------------------------------------------------------------------------
hu_ps_phylum <- tax_glom(hu_ps_rel, taxrank = "Phylum", NArm = FALSE)
hu_df_phylum <- psmelt(hu_ps_phylum)

hu_df_phylum <- hu_df_phylum %>%
  mutate(
    Phylum = ifelse(is.na(Phylum), "Unclassified", as.character(Phylum)),
    Phylum = gsub("^[a-z]__", "", Phylum)
  )

rare_phyla <- hu_df_phylum %>%
  group_by(Phylum) %>%
  summarize(Mean_Abundance = mean(Abundance), .groups = "drop") %>%
  filter(Mean_Abundance < 0.05) %>%
  pull(Phylum)

hu_df_phylum <- hu_df_phylum %>%
  mutate(Phylum = ifelse(Phylum %in% rare_phyla, "Others < 5%", Phylum)) %>%
  group_by(Sample, Treatment, Phylum) %>%
  summarize(Abundance = sum(Abundance), .groups = "drop")

ordered_phyla <- c(setdiff(unique(hu_df_phylum$Phylum), "Others < 5%"), "Others < 5%")
hu_df_phylum$Phylum <- factor(hu_df_phylum$Phylum, levels = ordered_phyla)

hu_p_phylum <- ggplot(hu_df_phylum, aes(x = Sample, y = Abundance, fill = Phylum)) +
  geom_bar(stat = "identity", position = "stack", width = 1, color = NA) +
  facet_grid(~ Treatment, scales = "free_x", space = "free_x") + 
  xlab("Samples") + ylab("Relative Abundance") +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0.01)) +
  theme_bw() + 
  theme(
    axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "right", legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 9), panel.spacing = unit(0.2, "lines")
  ) +
  guides(fill = guide_legend(ncol = 2))

print(hu_p_phylum)


# ------------------------------------------------------------------------------
# 2. ORDER LEVEL PLOT (2% Threshold)
# ------------------------------------------------------------------------------
hu_ps_order <- tax_glom(hu_ps_rel, taxrank = "Order", NArm = FALSE)
hu_df_order <- psmelt(hu_ps_order)

hu_df_order <- hu_df_order %>%
  mutate(
    Order = ifelse(is.na(Order), "Unclassified", as.character(Order)),
    Order = gsub("^[a-z]__", "", Order)
  )

rare_orders <- hu_df_order %>%
  group_by(Order) %>%
  summarize(Mean_Abundance = mean(Abundance), .groups = "drop") %>%
  filter(Mean_Abundance < 0.02) %>%
  pull(Order)

hu_df_order <- hu_df_order %>%
  mutate(Order = ifelse(Order %in% rare_orders, "Others < 2%", Order)) %>%
  group_by(Sample, Treatment, Order) %>%
  summarize(Abundance = sum(Abundance), .groups = "drop")

ordered_orders <- c(setdiff(unique(hu_df_order$Order), "Others < 2%"), "Others < 2%")
hu_df_order$Order <- factor(hu_df_order$Order, levels = ordered_orders)

hu_p_order <- ggplot(hu_df_order, aes(x = Sample, y = Abundance, fill = Order)) +
  geom_bar(stat = "identity", position = "stack", width = 1, color = NA) +
  facet_grid(~ Treatment, scales = "free_x", space = "free_x") + 
  xlab("Samples") + ylab("Relative Abundance") +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0.01)) +
  theme_bw() + 
  theme(
    axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "right", legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 9), panel.spacing = unit(0.2, "lines")
  ) +
  guides(fill = guide_legend(ncol = 2))

print(hu_p_order)


# ------------------------------------------------------------------------------
# 3. FAMILY LEVEL PLOT (1% Threshold, With Custom Colors)
# ------------------------------------------------------------------------------
hu_ps_fam <- tax_glom(hu_ps_rel, taxrank = "Family", NArm = FALSE)
hu_df_fam <- psmelt(hu_ps_fam)

hu_df_fam <- hu_df_fam %>%
  mutate(
    Family = ifelse(is.na(Family), "Unclassified", as.character(Family)),
    Family = gsub("^[a-z]__", "", Family)
  )

rare_families <- hu_df_fam %>%
  group_by(Family) %>%
  summarize(Mean_Abundance = mean(Abundance), .groups = "drop") %>%
  filter(Mean_Abundance < 0.01) %>%
  pull(Family)

hu_df_fam <- hu_df_fam %>%
  mutate(Family = ifelse(Family %in% rare_families, "Others < 1%", Family)) %>%
  group_by(Sample, Treatment, Family) %>%
  summarize(Abundance = sum(Abundance), .groups = "drop")

ordered_families <- c(setdiff(unique(hu_df_fam$Family), "Others < 1%"), "Others < 1%")
hu_df_fam$Family <- factor(hu_df_fam$Family, levels = ordered_families)

custom_family_colors <- c(
  "67-14"                  = "#E31A1C", "Bacillaceae"            = "#1F78B4", 
  "Caulobacteraceae"       = "#33A02C", "Chitinophagaceae"       = "#FF7F00", 
  "Devosiaceae"            = "#6A3D9A", "Flavobacteriaceae"      = "#A6CEE3", 
  "Hyphomicrobiaceae"      = "#B2DF8A", "Isosphaeraceae"         = "#FDBF6F", 
  "JG30-KF-CM45"           = "#CAB2D6", "Microbacteriaceae"      = "#FB9A99", 
  "Microtrichaceae"        = "#FFFF99", "Nocardioidaceae"        = "#B15928", 
  "Paenibacillaceae"       = "#8DD3C7", "Pirellulaceae"          = "#BEBADA", 
  "Pseudomonadaceae"       = "#FB8072", "Pseudonocardiaceae"     = "#80B1D3", 
  "Rhizobiaceae"           = "#FDB462", "Rhodobacteraceae"       = "#B3DE69", 
  "Solirubrobacteraceae"   = "#FCCDE5", "Sphingomonadaceae"      = "#BC80BD", 
  "Staphylococcaceae"      = "#CCEBC5", "Thermoactinomycetaceae" = "#FFED6F", 
  "Trueperaceae"           = "#1B9E77", "Xanthomonadaceae"       = "#D95F02", 
  "Others < 1%"            = "darkgray"
)

hu_p_family <- ggplot(hu_df_fam, aes(x = Sample, y = Abundance, fill = Family)) +
  geom_bar(stat = "identity", position = "stack", width = 1, color = NA) +
  facet_grid(~ Treatment, scales = "free_x", space = "free_x") + 
  xlab("Samples") + ylab("Relative Abundance") +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0.01)) +
  scale_fill_manual(values = custom_family_colors) + 
  theme_bw() + 
  theme(
    axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "right", legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 9), panel.spacing = unit(0.2, "lines")
  ) +
  guides(fill = guide_legend(ncol = 2))

print(hu_p_family)

# ==============================================================================
# STEP 6: VENN DIAGRAM OF SHARED FAMILIES
# ==============================================================================

library(ggVennDiagram)

# 1. Re-melt the family-level phyloseq object to get all raw families 
# (Before the "Others < 1%" grouping was applied in Step 5)
hu_df_venn <- psmelt(hu_ps_fam)

# Clean Family names and handle NAs
hu_df_venn <- hu_df_venn %>%
  mutate(
    Family = ifelse(is.na(Family), "Unclassified", as.character(Family)),
    Family = gsub("^[a-z]__", "", Family)
  )

# 2. Calculate MEAN relative abundance for each family PER Treatment
venn_summary <- hu_df_venn %>%
  group_by(Treatment, Family) %>%
  summarize(Mean_Abundance = mean(Abundance), .groups = "drop")

# 3. Create a list of families present (Mean Abundance > 0) in each Treatment
# Using your exact custom order: "Initial", "A", "B", "C"
Treatment_levels <- c("Initial", "NM", "LM", "HM")

venn_list <- lapply(Treatment_levels, function(trt) {
  venn_summary %>%
    filter(Treatment == trt & Mean_Abundance > 0) %>%
    pull(Family) %>%
    unique()
})
names(venn_list) <- Treatment_levels

# 4. Generate the Venn Diagram
hu_p_venn <- ggVennDiagram(
  venn_list, 
  label_alpha = 0, # Removes the white background boxes behind the numbers
  set_color = "black"
) +
  scale_fill_gradient(low = "white", high = "#1F78B4") + # Adjust colors as desired
  labs(
    title = "Shared Taxonomic Families Across Treatments",
    subtitle = "Based on mean relative abundance > 0 per Treatment group"
  ) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 12)
  )

print(hu_p_venn)
