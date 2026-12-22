#!/usr/bin/env Rscript
# Single-end DADA2 for PRJNA1314443 (341F V3-V4, 235 bp after primer removal).
suppressMessages(library(dada2))
BASE <- Sys.getenv("BILIARY_PREPROCESS_ROOT")
if (!nzchar(BASE)) stop("Set BILIARY_PREPROCESS_ROOT to the prepared scratch directory.")
TRIM <- file.path(BASE, "work", "trim", "mao")
OUT <- file.path(BASE, "work", "dada2", "mao")
if (file.exists(file.path(OUT, "genus_table.tsv"))) stop("Use a new preprocessing output directory.")
FILT <- file.path(OUT, "filtered")
dir.create(FILT, recursive = TRUE, showWarnings = FALSE)

fs <- sort(list.files(TRIM, pattern = "_1.fq.gz$", full.names = TRUE))
cat("samples:", length(fs), "\n")
filt <- file.path(FILT, basename(fs))
out <- filterAndTrim(fs, filt, maxN = 0, maxEE = 2, truncQ = 2, truncLen = 220,
                     rm.phix = TRUE, compress = TRUE, multithread = 8, verbose = TRUE)
print(out)
keep <- file.exists(filt) & file.size(filt) > 1000
cat("passed:", sum(keep), "\n")
filt <- filt[keep]

set.seed(42)
err <- learnErrors(filt, multithread = 8, verbose = TRUE)
dd <- dada(derepFastq(filt, verbose = FALSE), err = err, multithread = 8, pool = FALSE, verbose = TRUE)
st <- makeSequenceTable(dd)
cat("seqtab:", dim(st), "\n")
nochim <- removeBimeraDenovo(st, method = "consensus", multithread = 8, verbose = TRUE)
cat("nochim:", dim(nochim), "\n")
saveRDS(nochim, file.path(OUT, "seqtab_nochim.rds"))

tax <- assignTaxonomy(nochim, file.path(BASE, "work", "refs", "silva138_dada2.fa"),
                     multithread = 8, minBoot = 50)
saveRDS(tax, file.path(OUT, "taxonomy.rds"))
g <- tax[, 6]; g[is.na(g)] <- "unassigned"
gt <- rowsum(t(nochim), group = g)
write.table(t(gt), file.path(OUT, "genus_table.tsv"), sep = "\t", quote = FALSE, col.names = NA)
cat("genus table:", dim(t(gt)), "\n")
