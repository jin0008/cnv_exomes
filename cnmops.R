# cn.mops for one kit, batch by batch.
# usage: cnmops.R samples.tsv kit bins.bed countdir batches.tsv outdir
suppressMessages({library(cn.mops)})
a <- commandArgs(TRUE); outdir <- a[6]
MIN_N <- 6                                         # cn.mops needs about six samples to fit its model
s <- read.delim(a[1], colClasses = "character", na.strings = character())
s <- s[s$kit == a[2] & s$call != "no", ]
b <- read.delim(a[5], colClasses = c(sample = "character"))
s$batch <- b$batch[match(s$sample, b$sample)]
bins <- read.table(a[3], col.names = c("chr", "start", "end"))

run <- function(ids, rows, tag) {
  out <- file.path(outdir, paste0(tag, ".tsv"))
  if (file.exists(out)) return(invisible())
  if (length(ids) < MIN_N) { message(tag, ": only ", length(ids), " samples, skipped"); return(invisible()) }
  M <- vapply(ids, function(x) scan(file.path(a[4], paste0(x, ".txt")), quiet = TRUE)[rows], numeric(length(rows)))
  keep <- apply(M, 1, median) >= 10
  # setNames below keeps sample names that R would otherwise alter
  gr <- GRanges(bins$chr[rows][keep], IRanges(bins$start[rows][keep] + 1, bins$end[rows][keep]))
  M <- M[keep, ]; storage.mode(M) <- "integer"; colnames(M) <- paste0("S", seq_along(ids))
  mcols(gr) <- M
  res <- tryCatch(calcIntegerCopyNumbers(exomecn.mops(gr)), error = function(e) {
    if (grepl("No CNV regions", conditionMessage(e))) NULL else stop(e) })
  d <- if (is.null(res)) data.frame() else as.data.frame(cnvs(res))
  if (nrow(d)) d <- data.frame(sample = ids[as.integer(sub("^S", "", d$sampleName))], chromosome = d$seqnames,
                               start = d$start - 1, end = d$end, median = d$median, mean = d$mean, CN = d$CN)
  write.table(d, paste0(out, ".tmp"), sep = "\t", quote = FALSE, row.names = FALSE)
  file.rename(paste0(out, ".tmp"), out)
}
for (k in sort(unique(s$batch))) {
  x <- s[s$batch == k, ]
  run(x$sample, which(!bins$chr %in% c("chrX", "chrY")), paste0("batch", k, ".autosome"))
  run(x$sample[x$sex == "F"], which(bins$chr == "chrX"), paste0("batch", k, ".female"))
  run(x$sample[x$sex == "M"], which(bins$chr %in% c("chrX", "chrY")), paste0("batch", k, ".male"))
}
