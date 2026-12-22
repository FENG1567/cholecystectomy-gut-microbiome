suppressPackageStartupMessages(library(data.table))
base <- normalizePath(".")
inp <- file.path(base, "input")
set.seed(20261210)
xs <- as.matrix(readRDS(file.path(inp, "species_clr_pro.Rds")))
p <- as.data.frame(readRDS(file.path(inp, "phenotype_inf.Rds")))
common <- intersect(rownames(xs), rownames(p))
xs <- xs[common, , drop=FALSE]
p <- p[common, , drop=FALSE]
med <- function(X, ix) apply(X[ix, , drop=FALSE], 2, median)
defs <- list(
  c("ZhangYF_2020", "Berberine", "Placebo"),
  c("ZhangXY_2021", "Acarbose", "Vlidagliptin"),
  c("GuYY_2017", "Acarbose", "Glipizide")
)
blocks <- list(); source_rows <- list()
for (d in defs) {
  co <- d[1]; trt <- d[2]; ctl <- d[3]
  z <- p[p$Cohort == co & p$Drug %in% c(trt, ctl), , drop=FALSE]
  tt <- unique(as.character(z$Time))
  nn <- suppressWarnings(as.numeric(gsub("[^0-9.-]", "", tt)))
  tt <- tt[order(nn, tt)]
  if (length(tt) < 2) stop(paste("fewer than two visits", co))
  t0 <- tt[1]; t1 <- tt[length(tt)]
  paired <- function(a) {
    out <- list()
    for (id in unique(as.character(z$PID[z$Drug == a]))) {
      i0 <- which(as.character(z$PID) == id & z$Drug == a & as.character(z$Time) == t0)
      i1 <- which(as.character(z$PID) == id & z$Drug == a & as.character(z$Time) == t1)
      if (length(i0) == 1 && length(i1) == 1) out[[id]] <- c(post=i1, pre=i0)
    }
    out
  }
  pt <- paired(trt); pc <- paired(ctl)
  it <- which(z$Drug == trt & as.character(z$Time) == t1)
  ic <- which(z$Drug == ctl & as.character(z$Time) == t1)
  if (!length(pt) || !length(pc) || !length(it) || !length(ic)) stop(paste("missing pairs", co))
  dx <- med(xs, match(rownames(z)[it], rownames(xs))) - med(xs, match(rownames(z)[ic], rownames(xs)))
  dt <- do.call(rbind, lapply(pt, function(v) xs[match(rownames(z)[v["post"]], rownames(xs)), ] - xs[match(rownames(z)[v["pre"]], rownames(xs)), ]))
  dc <- do.call(rbind, lapply(pc, function(v) xs[match(rownames(z)[v["post"]], rownames(xs)), ] - xs[match(rownames(z)[v["pre"]], rownames(xs)), ]))
  dw <- apply(dt, 2, median) - apply(dc, 2, median)
  units <- data.table(cohort=co, taxon=colnames(xs), dx=as.numeric(dx), dw=as.numeric(dw))
  units[, ratio := fifelse(is.finite(dx) & dx != 0, dw/dx, NA_real_)]
  blocks[[co]] <- units
  source_rows[[co]] <- data.table(
    cohort=co, treatment_arm=trt, comparator_arm=ctl,
    pre_visit=t0, post_visit=t1,
    paired_treatment=length(pt), paired_comparator=length(pc),
    post_n_treatment=length(it), post_n_comparator=length(ic),
    species_units=ncol(xs), nonzero_dx=sum(is.finite(dx) & dx != 0),
    dx_zero=sum(is.finite(dx) & dx == 0), dx_nonfinite=sum(!is.finite(dx))
  )
}
all_units <- rbindlist(blocks)
source <- rbindlist(source_rows)
cutoffs <- c(0, 0.001, 0.01, 0.05, 0.1, 0.25, 0.5)
cutoff_rows <- list()
for (co in c("ALL", names(blocks))) {
  d <- if (co == "ALL") all_units else blocks[[co]]
  for (thr in cutoffs) {
    keep <- is.finite(d$dx) & is.finite(d$dw) & abs(d$dx) > thr
    r <- d$dw[keep] / d$dx[keep]
    cutoff_rows[[length(cutoff_rows)+1]] <- data.table(
      cohort=co, abs_dx_gt=thr, units_total=nrow(d), eligible_units=length(r),
      excluded_units=nrow(d)-length(r), median_ratio=if(length(r)) median(r) else NA_real_,
      q25=if(length(r)) unname(quantile(r, .25)) else NA_real_,
      q75=if(length(r)) unname(quantile(r, .75)) else NA_real_,
      mean_ratio=if(length(r)) mean(r) else NA_real_,
      ratio_min=if(length(r)) min(r) else NA_real_,
      ratio_max=if(length(r)) max(r) else NA_real_
    )
  }
}
# Whole-cohort holdout. Each fold estimates both coefficients only from the other two trials.
loco_rows <- list()
for (held in names(blocks)) {
  train <- all_units[cohort != held]
  test <- blocks[[held]]
  for (thr in c(0, 0.01, 0.05, 0.1, 0.25)) {
    ok <- is.finite(train$dx) & is.finite(train$dw) & abs(train$dx) > thr
    r <- train$dw[ok] / train$dx[ok]
    km <- if(length(r)) median(r) else NA_real_
    ols <- if(sum(ok) && sum(train$dx[ok]^2) > 0) sum(train$dx[ok]*train$dw[ok]) / sum(train$dx[ok]^2) else NA_real_
    scored <- list(`ratio_median`=km, `origin_OLS_shrinkage`=ols, `null_k0`=0, `identity_k1`=1)
    for (method in names(scored)) {
      k <- scored[[method]]
      loco_rows[[length(loco_rows)+1]] <- data.table(
        held_out_cohort=held, training_cohorts=paste(setdiff(names(blocks), held), collapse=";"),
        method=method, training_abs_dx_gt=thr, k_training=k,
        n_training_units=nrow(train), n_eligible_ratio_units=if(method=="ratio_median") length(r) else if(method=="origin_OLS_shrinkage") sum(ok) else NA_integer_,
        n_test_units=nrow(test), mae=mean(abs(test$dw-k*test$dx)),
        mae_null=mean(abs(test$dw)), mae_identity=mean(abs(test$dw-test$dx))
      )
    }
  }
}
fwrite(all_units, "ratio_units_aggregate.csv")
fwrite(source, "source_arms_visits_aggregate.csv")
fwrite(rbindlist(cutoff_rows), "ratio_cutoff_sensitivity.csv")
fwrite(rbindlist(loco_rows), "loco_shrinkage_comparator.csv")
cat("training rows", nrow(p), "species", ncol(xs), "cohorts", length(blocks), "units", nrow(all_units), "\n")
cat("completed aggregate calibration audit\n")

