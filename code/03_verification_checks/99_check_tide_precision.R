# Rscript 99_check_tide_precision.R <archived-samples.csv> <archived-results.csv> <output.csv>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
d <- read.csv(args[[1L]], check.names = FALSE)
ref <- read.csv(args[[2L]])
stopifnot(nrow(d) == 403L, !anyDuplicated(d$sample), sum(d$GPNMB_group == 'High') == 200L)
if (all(startsWith(d$sample, 'TCGA-'))) {
  stopifnot(!anyDuplicated(substr(d$sample, 1L, 12L)), all(substr(d$sample, 14L, 15L) == '01'))
} else {
  stopifnot(all(grepl('^specimen_[0-9]{3}$', d$sample)))
}
metrics <- c(TIDE='TIDE',Dysfunction='Dysfunction',Exclusion='Exclusion',CD8='CD8',MDSC='MDSC',CAF='CAF',TAM.M2='TAM M2')
result <- do.call(rbind, lapply(names(metrics), function(key) {
  x <- d[[metrics[[key]]]][d$GPNMB_group == 'High']; y <- d[[metrics[[key]]]][d$GPNMB_group == 'Low']
  stopifnot(length(x) == 200L, length(y) == 203L, all(is.finite(c(x,y))))
  nx <- length(x); ny <- length(y); n <- as.double(nx + ny)
  values <- c(x,y); tie_sizes <- as.double(table(values))
  W <- sum(rank(values)[seq_len(nx)]) - nx * (nx+1)/2
  center <- nx*ny/2
  sd_W <- sqrt(nx*ny/12 * ((n+1) - sum(tie_sizes^3 - tie_sizes)/(n*(n-1))))
  z <- sign(W - center) * max(0, abs(W-center) - .5) / sd_W
  p <- min(1, exp(log(2) + pnorm(-abs(z), log.p=TRUE)))
  data.frame(Metric=key,n_High=nx,n_Low=ny,median_High=median(x),median_Low=median(y),
    W=W,Z=z,p_raw=p,cliffs_delta=2*W/(nx*ny)-1)
}))
result$p_adj_BH <- p.adjust(result$p_raw, 'BH')
stopifnot(identical(result$Metric, ref$Metric), all(result$p_raw>0),
  max(abs(result$cliffs_delta-ref$cliffs_delta)) < 1e-12,
  max(abs(result$median_High-ref$median_High)) < 1e-12,
  max(abs(result$median_Low-ref$median_Low)) < 1e-12)
m <- ref$p_raw>0
stopifnot(max(abs(result$p_raw[m]-ref$p_raw[m])) < 1e-12)
write.csv(result, args[[3L]], row.names=FALSE)
print(result, digits=9)
print(R.version.string)
