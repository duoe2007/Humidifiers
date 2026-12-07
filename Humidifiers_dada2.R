# ==============================================================================
# SCRIPT 1: DADA2 PIPELINE & PHYLOSEQ OBJECT CREATION
# ==============================================================================

cat("Working directory:", getwd(), "\n\n")
setwd("H:/My Drive/Classes/Cure Lab Fall 2026/dataset/by_groups/Humidifiers")


# ==============================================================================
# STEP 1: LOAD LIBRARIES & INITIALIZE CACHING
# ==============================================================================
library(tidyverse) 
library(dada2)     
library(phyloseq)  
library(picante)   
library(DECIPHER)  
library(phangorn)  

# Create cache directory so computationally heavy steps only run ONCE:
hu_cache_dir <- "hu_cache"
if (!dir.exists(hu_cache_dir)) dir.create(hu_cache_dir)

hu_run_or_load <- function(file_name, expr) {
  cache_path <- file.path(hu_cache_dir, file_name)
  if (file.exists(cache_path)) {
    cat("[CACHE HIT] Loading:", cache_path, "\n")
    return(readRDS(cache_path))
  } else {
    cat("[COMPUTING] Running:", file_name, "...\n")
    res <- eval.parent(substitute(expr))
    saveRDS(res, cache_path)
    return(res)
  }
}


# ==============================================================================
# STEP 2: LOAD METADATA & LOCATE FASTQ FILES
# ==============================================================================
hu_metadata <- read.csv("sample.metadata.csv", sep = "\t", stringsAsFactors = FALSE)
if (ncol(hu_metadata) == 1) {
  hu_metadata <- read.csv("sample.metadata.csv", sep = ",", stringsAsFactors = FALSE)
}

names(hu_metadata) <- trimws(names(hu_metadata))
treat_col <- names(hu_metadata)[tolower(names(hu_metadata)) == "treatment"][1]
id_col    <- names(hu_metadata)[tolower(names(hu_metadata)) %in% c("sample_id", "sampleid")][1]

if (is.na(treat_col) || is.na(id_col)) {
  stop("Metadata must contain 'Treatment' and 'sample_id' (or 'sampleid') columns.")
}

hu_metadata$Treatment <- trimws(as.character(hu_metadata[[treat_col]]))
hu_metadata$raw_id    <- trimws(as.character(hu_metadata[[id_col]]))

hu_data_path <- "data"
hu_fnFs <- sort(list.files(hu_data_path, pattern = "_R1.fastq.gz", full.names = TRUE))
hu_fnRs <- sort(list.files(hu_data_path, pattern = "_R2.fastq.gz", full.names = TRUE))

if (length(hu_fnFs) == 0 || length(hu_fnRs) == 0) {
  stop("No FASTQ files found in '", hu_data_path, "'.")
}

hu_sample.names <- sapply(strsplit(basename(hu_fnFs), "_R1"), `[`, 1)

if (all(grepl("^[0-9]+$", hu_metadata$raw_id))) {
  prefix <- sub("_[0-9]+V4V4$", "", hu_sample.names[1])
  hu_metadata$sample_id <- paste0(prefix, "_", hu_metadata$raw_id, "V4V4")
} else {
  hu_metadata$sample_id <- hu_metadata$raw_id
}

hu_metadata <- hu_metadata %>% column_to_rownames(var = "sample_id")
hu_sample_data_obj <- sample_data(hu_metadata)


# ==============================================================================
# STEP 3: DADA2 PIPELINE
# ==============================================================================
hu_filtFs <- file.path(hu_data_path, "hu_filtered", paste0(hu_sample.names, "_F_filt.fastq.gz"))
hu_filtRs <- file.path(hu_data_path, "hu_filtered", paste0(hu_sample.names, "_R_filt.fastq.gz"))
names(hu_filtFs) <- hu_sample.names
names(hu_filtRs) <- hu_sample.names

hu_out <- hu_run_or_load("hu_out.rds", {
  filterAndTrim(
    hu_fnFs, hu_filtFs, hu_fnRs, hu_filtRs,
    truncLen = c(240, 160), maxN = 0, maxEE = c(2, 2), truncQ = 2, rm.phix = TRUE,
    compress = TRUE, multithread = TRUE
  )
})

hu_exists <- file.exists(hu_filtFs) & file.exists(hu_filtRs)
hu_filtFs <- hu_filtFs[hu_exists]
hu_filtRs <- hu_filtRs[hu_exists]

hu_errF <- hu_run_or_load("hu_errF.rds", {
  learnErrors(hu_filtFs, nbases = 1e7, multithread = FALSE, verbose = TRUE)
})

hu_errR <- hu_run_or_load("hu_errR.rds", {
  learnErrors(hu_filtRs, nbases = 1e7, multithread = FALSE, verbose = TRUE)
})

hu_seqtab.nochim <- hu_run_or_load("hu_seqtab_nochim.rds", {
  hu_dadaFs  <- dada(hu_filtFs, err = hu_errF, pool = FALSE, multithread = FALSE)
  hu_dadaRs  <- dada(hu_filtRs, err = hu_errR, pool = FALSE, multithread = FALSE)
  hu_mergers <- mergePairs(hu_dadaFs, hu_filtFs, hu_dadaRs, hu_filtRs, verbose = TRUE)
  hu_seqtab  <- makeSequenceTable(hu_mergers)
  removeBimeraDenovo(hu_seqtab, method = "consensus", multithread = FALSE, verbose = TRUE)
})

hu_silva_ref <- "../../silva_nr99_v138.1_train_set.fa.gz"
if (!file.exists(hu_silva_ref)) {
  cat("Downloading SILVA v138.1 training database...\n")
  options(timeout = 600)
  download.file(
    url = "https://zenodo.org/record/4587955/files/silva_nr99_v138.1_train_set.fa.gz?download=1",
    destfile = hu_silva_ref, mode = "wb"
  )
}

hu_taxa <- hu_run_or_load("hu_taxa.rds", {
  assignTaxonomy(hu_seqtab.nochim, hu_silva_ref, tryRC = FALSE, multithread = FALSE, verbose = TRUE)
})

hu_tree <- hu_run_or_load("hu_tree.rds", {
  seqs <- getSequences(hu_seqtab.nochim)
  names(seqs) <- seqs
  alignment <- AlignSeqs(DNAStringSet(seqs), anchor = NA, verbose = FALSE)
  phang_align <- phyDat(as(alignment, "matrix"), type = "DNA")
  dm <- dist.ml(phang_align)
  treeNJ <- NJ(dm)
  midpoint(treeNJ)
})


# ==============================================================================
# STEP 4: CONSTRUCT & SAVE MASTER PHYLOSEQ OBJECT
# ==============================================================================
missing_ids <- setdiff(rownames(hu_seqtab.nochim), rownames(hu_metadata))
if (length(missing_ids) > 0) {
  stop("Sample ID mismatch! FASTQ samples missing from metadata: ", paste(missing_ids, collapse = ", "))
}

hu_ps <- phyloseq(
  otu_table(hu_seqtab.nochim, taxa_are_rows = FALSE),
  hu_sample_data_obj,
  tax_table(hu_taxa),
  phy_tree(hu_tree)
)

hu_ps <- prune_taxa(taxa_sums(hu_ps) > 0, hu_ps)
hu_ps <- prune_samples(sample_sums(hu_ps) > 0, hu_ps)

# Create final output directory and save the phyloseq object
out_dir <- "dada2_results_humidifiers"
if (!dir.exists(out_dir)) dir.create(out_dir)

saveRDS(hu_ps, file.path(out_dir, "humidifiers_phyloseq_obj.rds"))
cat("\nPipeline complete! Phyloseq object saved to:", file.path(out_dir, "humidifiers_phyloseq_obj.rds\n"))