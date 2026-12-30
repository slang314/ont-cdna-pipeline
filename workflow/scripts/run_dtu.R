# Differential transcript usage: DRIMSeq + stageR (Love, Soneson & Patro 2018 workflow)
suppressPackageStartupMessages({library(optparse); library(DRIMSeq); library(stageR)})
o <- parse_args(OptionParser(option_list = list(
  make_option("--counts", help = "TSV: feature_id, gene_id, samples..."), make_option("--samples"),
  make_option("--outdir"), make_option("--min_reps", type = "integer", default = 3L),
  make_option("--alpha", type = "double", default = 0.05))))
dir.create(o$outdir, showWarnings = FALSE, recursive = TRUE)
status <- data.frame(comparison = character(), status = character(), detail = character())
note <- function(a, b, d) status[nrow(status) + 1, ] <<- list(a, b, d)
x <- read.delim(o$counts, check.names = FALSE)
m <- read.delim(o$samples, check.names = FALSE, colClasses = "character", na.strings = NULL)
m <- m[m$condition != "", ]
tab <- table(m$condition); good <- sort(names(tab)[tab >= o$min_reps])
if (length(good) < 2) {
  note("all", "skipped", "fewer than 2 conditions with enough biological samples")
} else for (p in combn(good, 2, simplify = FALSE)) {
  id <- paste0(p[2], "_vs_", p[1]); s <- m[m$condition %in% p, ]
  r <- tryCatch({
    cts <- data.frame(gene_id = x$gene_id, feature_id = x$feature_id, x[, s$sample], check.names = FALSE)
    names(cts)[-(1:2)] <- make.names(s$sample)
    sm <- data.frame(sample_id = make.names(s$sample), condition = factor(s$condition, levels = p))
    d <- dmDSdata(counts = cts, samples = sm); k <- min(table(sm$condition))
    d <- dmFilter(d, min_samps_feature_expr = k, min_feature_expr = 5,
                  min_samps_feature_prop = k, min_feature_prop = 0.1,
                  min_samps_gene_expr = nrow(sm), min_gene_expr = 10)
    if (length(d) < 10) stop(structure(class = c("too_few", "error", "condition"),
      list(message = "fewer than 10 multi-isoform genes pass the expression filter", call = NULL)))
    design <- model.matrix(~condition, data = DRIMSeq::samples(d)); set.seed(1)
    d <- dmPrecision(d, design = design); d <- dmFit(d, design = design)
    d <- dmTest(d, coef = colnames(design)[2])
    g <- DRIMSeq::results(d); f <- DRIMSeq::results(d, level = "feature")
    g$pvalue[is.na(g$pvalue)] <- 1; f$pvalue[is.na(f$pvalue)] <- 1
    pc <- matrix(f$pvalue, ncol = 1, dimnames = list(f$feature_id, "transcript"))
    st <- stageRTx(pScreen = setNames(g$pvalue, g$gene_id), pConfirmation = pc,
                   pScreenAdjusted = FALSE, tx2gene = f[, c("feature_id", "gene_id")])
    st <- stageWiseAdjustment(st, method = "dtu", alpha = o$alpha)
    adj <- suppressWarnings(getAdjustedPValues(st, order = FALSE, onlySignificantGenes = FALSE))
    pr <- DRIMSeq::proportions(d)   # fitted proportion per condition, repeated for each sample
    names(pr)[-(1:2)] <- paste0("fitted_prop_", s$sample[match(names(pr)[-(1:2)], make.names(s$sample))])
    names(adj)[names(adj) == "gene"] <- "gene_padj_stageR"
    names(adj)[names(adj) == "transcript"] <- "transcript_padj_stageR"   # NA = gene not significant
    write.table(merge(pr, adj, by.x = c("gene_id", "feature_id"), by.y = c("geneID", "txID")),
                file.path(o$outdir, paste0(id, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    c("tested", paste(length(d), "genes tested;", sum(g$adj_pvalue < o$alpha, na.rm = TRUE), "significant"))
  }, too_few = function(e) c("skipped", conditionMessage(e)),
     error = function(e) c("FAILED", conditionMessage(e)))
  note(id, r[1], r[2])
}
write.table(status, file.path(o$outdir, "status.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (any(status$status == "FAILED")) { print(status); quit(status = 1) }   # crash != skipped
