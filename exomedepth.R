# ExomeDepth for one kit. usage: exomedepth.R samples.tsv kit bins.bed countdir outdir cores
suppressMessages({library(ExomeDepth); library(parallel)})
a <- commandArgs(TRUE); kit <- a[2]; outdir <- a[5]; cores <- as.integer(a[6])
MIN_REF <- 4
s <- read.delim(a[1], colClasses = "character", na.strings = character())
s <- s[s$kit == kit & s$call != "no", ]
bins <- read.table(a[3], col.names = c("chr", "start", "end"))
M <- vapply(s$sample, function(x) scan(file.path(a[4], paste0(x, ".txt")), quiet = TRUE), numeric(nrow(bins)))
colnames(M) <- s$sample
is.auto <- !bins$chr %in% c("chrX", "chrY")

fit_call <- function(i, refs, rows) {
  tot <- rowSums(M[, refs, drop = FALSE])
  keep <- rows[apply(M[rows, c(i, refs), drop = FALSE], 1, median) >= 10]   # poorly captured bins
  x <- suppressWarnings(new("ExomeDepth", test = M[keep, i], reference = tot[keep],
                            formula = "cbind(test, reference) ~ 1"))
  b <- bins[keep, ]
  x <- CallCNVs(x, transition.probability = 1e-4, chromosome = b$chr,
                start = b$start, end = b$end, name = paste0("b", keep))
  list(calls = x@CNV.calls, cor = cor(M[keep, i], tot[keep]))
}

choose_refs <- function(i, cand) {
  rows <- which(is.auto)
  select.reference.set(test.counts = M[rows, i], reference.counts = M[rows, cand, drop = FALSE],
                       bin.length = pmax(bins$end - bins$start, 1)[rows] / 1000,
                       n.bins.reduced = 10000)$reference.choice
}

one <- function(i) {
  id <- s$sample[i]; out <- file.path(outdir, paste0(id, ".tsv")); st <- file.path(outdir, paste0(id, ".stats"))
  if (file.exists(out) && file.exists(st)) return("done")
  unrel <- which(s$family != s$family[i])           # relatives share CNVs, never use them as reference
  res <- list(); stats <- NULL
  add <- function(part, cand, rows) {
    if (length(cand) < MIN_REF) return(invisible())
    refs <- match(choose_refs(i, cand), s$sample)
    r <- fit_call(i, refs, rows)
    stats <<- rbind(stats, data.frame(sample = id, part = part, n_ref = length(refs), cor = r$cor))
    if (nrow(r$calls)) res[[part]] <<- cbind(sample = id, r$calls)
  }
  add("autosome", unrel, which(is.auto))
  # chrX and chrY are compared with samples of the same sex only
  if (s$sex[i] != "NA") {
    rows <- if (s$sex[i] == "M") which(!is.auto) else which(bins$chr == "chrX")
    add("sex", unrel[s$sex[unrel] == s$sex[i]], rows)
  }
  calls <- if (length(res)) do.call(rbind, res) else data.frame()
  if (nrow(calls)) calls <- calls[, c("sample", "chromosome", "start", "end", "type", "nexons", "BF", "reads.ratio")]
  write.table(calls, paste0(out, ".tmp"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(stats, st, sep = "\t", quote = FALSE, row.names = FALSE)
  file.rename(paste0(out, ".tmp"), out)
  "ok"
}
r <- mclapply(seq_len(nrow(s)), function(i) tryCatch(suppressMessages(one(i)), error = function(e) paste("ERROR", s$sample[i], conditionMessage(e))),
              mc.cores = cores, mc.preschedule = FALSE)
bad <- grep("^(ok|done)$", vapply(r, function(x) as.character(x)[1], ""), invert = TRUE)
if (length(bad)) { print(r[bad]); quit(status = 1) }
