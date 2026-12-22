#!/usr/bin/env Rscript
# DADA2 for one 16S V3-V4 batch. Usage: Rscript 02_dada2.R <ds> <threads>
suppressMessages(library(dada2))

args <- commandArgs(trailingOnly = TRUE)
ds <- args[1]
threads <- as.integer(args[2])
BASE <- Sys.getenv("BILIARY_PREPROCESS_ROOT")
if (!nzchar(BASE)) stop("Set BILIARY_PREPROCESS_ROOT to the prepared scratch directory.")
OUT <- file.path(BASE, "work", "dada2", ds)
if (file.exists(file.path(OUT, "genus_table.tsv"))) stop("Use a new preprocessing output directory.")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
FILT <- file.path(OUT, "filtered")
dir.create(FILT, showWarnings = FALSE)

man <- read.delim(file.path(BASE, "work", "manifest", paste0("manifest_", ds, ".tsv")),
                  stringsAsFactors = FALSE)
trimdir <- file.path(BASE, "work", "trim", ds)
fnFs <- file.path(trimdir, paste0(man$sample, "_1.fq.gz"))
fnRs <- file.path(trimdir, paste0(man$sample, "_2.fq.gz"))
keep <- file.exists(fnFs) & file.exists(fnRs) & file.size(fnFs) > 0 & file.size(fnRs) > 0
cat("samples in manifest:", nrow(man), " present:", sum(keep), "\n")
man <- man[keep, ]; fnFs <- fnFs[keep]; fnRs <- fnRs[keep]

filtFs <- file.path(FILT, paste0(man$sample, "_1.filt.fastq.gz"))
filtRs <- file.path(FILT, paste0(man$sample, "_2.filt.fastq.gz"))

cat("filterAndTrim\n")
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, maxN = 0, maxEE = c(2, 2), truncLen = c(250, 250),
                     truncQ = 2, rm.phix = TRUE, compress = TRUE,
                     multithread = threads, verbose = TRUE)
write.csv(data.frame(sample = rownames(out), out), file.path(OUT, "filter_stats.csv"), row.names = FALSE)

keep2 <- file.exists(filtFs) & file.size(filtFs) > 1000
cat("passed filter:", sum(keep2), "\n")
filtFs <- filtFs[keep2]; filtRs <- filtRs[keep2]; man <- man[keep2, ]

cat("learnErrors\n")
set.seed(42)
errF <- learnErrors(filtFs, multithread = threads, verbose = TRUE)
errR <- learnErrors(filtRs, multithread = threads, verbose = TRUE)
saveRDS(list(errF = errF, errR = errR), file.path(OUT, "errors.rds"))

cat("dada forward\n")
derepF <- derepFastq(filtFs, verbose = FALSE)
ddF <- dada(derepF, err = errF, multithread = threads, pool = FALSE, verbose = TRUE)
cat("dada reverse\n")
derepR <- derepFastq(filtRs, verbose = FALSE)
ddR <- dada(derepR, err = errR, multithread = threads, pool = FALSE, verbose = TRUE)

cat("mergePairs\n")
mergers <- vector("list", length(filtFs))
for (i in seq_along(filtFs)) {
  mergers[[i]] <- mergePairs(ddF[[i]], derepF[[i]], ddR[[i]], derepR[[i]],
                             minOverlap = 12, maxMismatch = 0, verbose = FALSE)
  if (i %% 10 == 0) cat(" merged", i, "\n")
}
seqtab <- makeSequenceTable(mergers)
cat("seqtab dim:", dim(seqtab), "\n")

cat("removeBimeraDenovo\n")
seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = threads, verbose = TRUE)

cat("assignTaxonomy\n")
ref <- file.path(BASE, "work", "refs", "silva138_dada2.fa")
tax <- assignTaxonomy(seqtab.nochim, ref, multithread = threads, minBoot = 50, verbose = TRUE)

saveRDS(seqtab.nochim, file.path(OUT, "seqtab_nochim.rds"))
saveRDS(tax, file.path(OUT, "taxonomy.rds"))

genus <- tax[, 6]
genus[is.na(genus)] <- "unassigned"
gt <- rowsum(t(seqtab.nochim), group = genus)
write.table(t(gt), file.path(OUT, "genus_table.tsv"), sep = "\t", quote = FALSE, col.names = NA)

reads <- data.frame(sample = rownames(seqtab.nochim),
                    merged = rowSums(seqtab),
                    nonchim = rowSums(seqtab.nochim))
reads <- merge(man[, c("sample", "run")], reads, by = "sample", all.x = TRUE)
write.csv(reads, file.path(OUT, "read_tracking.csv"), row.names = FALSE)
cat("DONE", ds, "\n")
