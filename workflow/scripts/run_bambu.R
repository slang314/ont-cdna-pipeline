suppressPackageStartupMessages({library(optparse); library(bambu)})
o <- parse_args(OptionParser(option_list = list(
  make_option("--bams"), make_option("--labels"), make_option("--gtf"),
  make_option("--fasta"), make_option("--outdir"),
  make_option("--rcdir"), make_option("--threads", type = "integer", default = 1L),
  make_option("--low_memory", type = "logical", default = TRUE))))
bams <- strsplit(o$bams, ",")[[1]]; labels <- strsplit(o$labels, ",")[[1]]
dir.create(o$outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(o$rcdir, showWarnings = FALSE, recursive = TRUE)
ann <- prepareAnnotations(o$gtf)
# lowMemory = TRUE only for machines with < 32 GB RAM (config: bambu_low_memory)
# FaFile, not a path: for a character genome bambu first checks BSgenome::available.genomes(),
# which needs BiocManager and internet access
se <- bambu(reads = bams, annotations = ann, genome = Rsamtools::FaFile(o$fasta), stranded = TRUE,
            ncore = o$threads, lowMemory = o$low_memory, yieldSize = 200000, rcOutDir = o$rcdir)
stopifnot(ncol(se) == length(labels))
# bambu names columns from the file names; check order rather than assume it
stopifnot(all(mapply(function(b, n) startsWith(n, sub("\\.bam$", "", basename(b))), bams, colnames(se))))
colnames(se) <- labels
writeBambuOutput(se, path = o$outdir)
saveRDS(se, file.path(o$outdir, "bambu_se.rds"))
