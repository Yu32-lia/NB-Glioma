# One pair per run. Trait 1 is neuroblastoma.
library(data.table)
library(cfdr.pleio)
a <- commandArgs(TRUE)
if (length(a) != 4L) stop("Usage: Rscript 02_condFDR.R NB.tsv glioma.tsv REF_DIR OUT_DIR")
read_trait <- function(path) {
  d <- fread(path, sep = "\t", select = c("SNP","CHR","BP","A1","A2","BETA","P"))
  d[, CHR := as.integer(sub("^chr", "", CHR, ignore.case = TRUE))]
  d[, c("A1","A2") := lapply(.SD, function(x) toupper(trimws(x))), .SDcols = c("A1","A2")]
  d[, c("BP","BETA","P") := lapply(.SD, as.numeric), .SDcols = c("BP","BETA","P")]
  d <- d[CHR %in% 1:22 & is.finite(BP) & BP > 0 & grepl("^rs[0-9]+$", SNP) &
         is.finite(BETA) & is.finite(P) & P > 0 & P <= 1 & A1 != A2 &
         A1 %in% c("A","C","G","T") & A2 %in% c("A","C","G","T")]
  stopifnot(!anyDuplicated(d$SNP))
  d[!(CHR == 6 & between(BP, 25000000, 34000000))]
}
m <- merge(read_trait(a[1]), read_trait(a[2]), by = c("SNP","CHR","BP"),
           suffixes = c("_NB","_GL"), sort = FALSE)
# Keep direct, swapped and strand-complement matches, including palindromes.
m <- m[paste0(A1_NB,A2_NB) == paste0(A1_GL,A2_GL) | paste0(A1_NB,A2_NB) == paste0(A2_GL,A1_GL) |
       paste0(A1_NB,A2_NB) == chartr("ACGT","TGCA",paste0(A1_GL,A2_GL)) |
       paste0(A1_NB,A2_NB) == chartr("ACGT","TGCA",paste0(A2_GL,A1_GL))]
stopifnot(nrow(m) > 0, dir.exists(a[3]))
cache <- file.path(a[4], "local_reference")
if (!dir.create(cache, recursive = TRUE)) stop("Use a fresh output directory for each pair")
fit <- cfdr_pleio$new()
fit$init_data(trait1 = as.data.frame(m[, .(SNP, BETA=BETA_NB, PVAL=P_NB)]),
              trait2 = as.data.frame(m[, .(SNP, BETA=BETA_GL, PVAL=P_GL)]),
              trait_names = c("NB","Glioma"), refdat = refdata_location(normalizePath(a[3])),
              local_refdat_path = normalizePath(cache), verbose = TRUE)
fit$initialize_pruning_index(n_iter = 50, seed = 154226, verbose = TRUE)
for (i in 1:2) fit$calculate_cond_fdr(fdr_trait = i, verbose = TRUE)
res <- as.data.table(fit$get_trait_results())[, .(SNP, cfdr12, cfdr21, conj_fdr)]
stopifnot(nrow(res) > 0, !anyDuplicated(res$SNP))
out <- merge(m, res, by = "SNP")
fwrite(out[order(CHR,BP)], file.path(a[4],"all.tsv"), sep = "\t", na = "NA")
