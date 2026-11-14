# Local PCA of one chromosome with lostruct; writes a table only (figures are drawn in Python).
# Usage: Rscript structure_localpca.R --lib DIR --genotypes FILE.tsv.gz --chrom NAME --out FILE.tsv
#        --window N --npc N --nmds N --prop P --ncorners N
args <- commandArgs(trailingOnly = TRUE)
opt <- list()
for (i in seq(1, length(args), by = 2)) opt[[sub("^--", "", args[i])]] <- args[i + 1]

suppressPackageStartupMessages({
    library(data.table)
    library(lostruct, lib.loc = opt$lib)
})
window <- as.integer(opt$window)
npc <- as.integer(opt$npc)
nmds <- as.integer(opt$nmds)
prop <- as.numeric(opt$prop)
ncorners <- as.integer(opt$ncorners)

geno <- fread(cmd = paste("gzip -dc", shQuote(opt$genotypes)), header = TRUE, na.strings = "NA")
pos <- geno$pos
x <- as.matrix(geno[, -1, with = FALSE])
storage.mode(x) <- "double"
nwin <- floor(nrow(x) / window)  # lostruct drops the incomplete last window
message(opt$chrom, ": ", nrow(x), " SNPs, ", nwin, " windows of ", window, " SNPs")

header <- c("chrom", "window", "start", "end", "n_snps", paste0("MDS", seq_len(max(1, min(nmds, nwin - 1)))), "corner")
if (nwin < 2) {
    message(opt$chrom, ": fewer than 2 windows, no local PCA")
    write(paste(header, collapse = "\t"), opt$out)
    quit(save = "no")
}

eig <- eigen_windows(x, k = npc, win = window)
ok <- which(!is.na(eig[, 1]))  # windows whose covariance could not be computed are dropped
if (length(ok) < 2) stop(opt$chrom, ": fewer than 2 usable windows")
d <- pc_dist(eig[ok, , drop = FALSE], npc = npc)
k <- min(nmds, length(ok) - 1)
mds <- matrix(cmdscale(d, k = k), ncol = k)

corner <- rep(NA_integer_, length(ok))
if (k >= 2) {
    cn <- corners(mds[, 1:2], prop = prop, k = ncorners)
    # a matrix (one column per corner), or a list when corners hold different numbers of windows
    if (is.matrix(cn)) cn <- lapply(seq_len(ncol(cn)), function(j) cn[, j])
    for (j in rev(seq_along(cn))) corner[cn[[j]]] <- j  # a window in two corners keeps the first
}

out <- data.table(chrom = opt$chrom, window = ok,
                  start = pos[(ok - 1) * window + 1], end = pos[ok * window], n_snps = window)
for (j in seq_len(k)) out[[paste0("MDS", j)]] <- signif(mds[, j], 10)
out$corner <- ifelse(is.na(corner), "", as.character(corner))
fwrite(out, opt$out, sep = "\t", quote = FALSE)
