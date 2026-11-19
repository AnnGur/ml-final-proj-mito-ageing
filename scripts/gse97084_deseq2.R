# Differential expression for GSE97084 (Robinson et al. 2017, Cell Metab): human vastus lateralis,
# young (18-30) and older (65-80) adults, 12 weeks of HIIT, resistance (RT) or combined (CT) training.
#
# Run from the project root (needs Bioconductor DESeq2):
#   Rscript scripts/gse97084_deseq2.R
# Writes data/processed/gse97084_deseq2.csv (long format: contrast, gene, log2FC, lfcSE, pvalue, padj, n)
#
# Contrasts
#   train_<arm>_<age>   : post vs pre, paired within subject   (design ~ subject + time)
#   train_all_<age>     : post vs pre, all arms pooled          (design ~ subject + time)
#   age_baseline        : Old vs Young, pre-training biopsies   (design ~ age)
suppressPackageStartupMessages(library(DESeq2))

dir_in <- "data/raw/human_exercise/gse97084"
out <- "data/processed/gse97084_deseq2.csv"

# ---- counts: two files, genes in rows; collapse Ensembl IDs to gene symbols by summing
read_counts <- function(f) read.delim(gzfile(file.path(dir_in, f)), check.names = FALSE)
c1 <- read_counts("GSE97084_GeneCount_raw.tsv.gz")
c2 <- read_counts("GSE97084_GeneCount_raw_2.tsv.gz")
stopifnot(identical(c1$GeneID, c2$GeneID))
counts <- cbind(c1[, grep("_GeneCount$", names(c1))], c2[, grep("_GeneCount$", names(c2))])
counts <- rowsum(as.matrix(counts), group = c1$GeneName)
colnames(counts) <- toupper(sub("^s_([^-]+)-.*$", "\\1", colnames(counts)))   # s_10B-180_GeneCount -> 10B (one file writes 18a)

# ---- sample table from the GEO SOFT titles: "10B Young Combined PreTraining"
soft <- readLines(gzfile(file.path(dir_in, "GSE97084_family.soft.gz")))
titles <- trimws(sub("^!Sample_title = ", "", grep("^!Sample_title", soft, value = TRUE)))
parts <- do.call(rbind, strsplit(titles, " "))
coldata <- data.frame(id = parts[, 1], age = parts[, 2], arm = parts[, 3], time = parts[, 4])
coldata$subject <- sub("[A-Z]$", "", coldata$id)
coldata$time <- factor(ifelse(coldata$time == "PostTraining", "post", "pre"), levels = c("pre", "post"))
coldata$age <- factor(coldata$age, levels = c("Young", "Old"))
coldata$arm <- c(HIIT = "HIIT", Resistance = "RT", Combined = "CT")[coldata$arm]

missing <- setdiff(colnames(counts), coldata$id)
if (length(missing)) message("count columns without GEO metadata (dropped): ", paste(missing, collapse = ", "))
counts <- counts[, coldata$id]
rownames(coldata) <- coldata$id
message(sprintf("%d genes x %d samples, %d subjects", nrow(counts), ncol(counts), length(unique(coldata$subject))))

run <- function(keep, design, contrast, name) {
  cd <- droplevels(coldata[keep, ])
  # paired designs: only subjects with both biopsies
  if ("subject" %in% all.vars(design)) {
    both <- names(which(table(cd$subject) == 2))
    cd <- droplevels(cd[cd$subject %in% both, ])
  }
  cd$subject <- factor(cd$subject)
  m <- counts[, rownames(cd)]
  m <- m[rowSums(m >= 10) >= max(3, floor(0.2 * ncol(m))), ]    # expressed-gene filter
  dds <- DESeqDataSetFromMatrix(m, cd, design)
  dds <- DESeq(dds, quiet = TRUE)
  r <- as.data.frame(results(dds, contrast = contrast))
  message(sprintf("%-22s n = %2d subjects / %3d samples, %5d genes, padj<0.05: %d",
                  name, length(unique(cd$subject)), ncol(m), nrow(r), sum(r$padj < 0.05, na.rm = TRUE)))
  data.frame(contrast = name, gene = rownames(r), log2FC = r$log2FoldChange, lfcSE = r$lfcSE,
             pvalue = r$pvalue, padj = r$padj, n = length(unique(cd$subject)))
}

res <- list()
for (age in c("Young", "Old")) {
  for (arm in c("HIIT", "RT", "CT")) {
    nm <- sprintf("train_%s_%s", arm, tolower(age))
    res[[nm]] <- run(coldata$age == age & coldata$arm == arm, ~ subject + time, c("time", "post", "pre"), nm)
  }
  nm <- sprintf("train_all_%s", tolower(age))
  res[[nm]] <- run(coldata$age == age, ~ subject + time, c("time", "post", "pre"), nm)
}
res$age_baseline <- run(coldata$time == "pre", ~ age, c("age", "Old", "Young"), "age_baseline")

dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
write.csv(do.call(rbind, res), out, row.names = FALSE)
message("wrote ", out)
