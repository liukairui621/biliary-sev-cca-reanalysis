# Run the shared W27 body with a donor-paired Wilcoxon implementation.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
project <- args[[1L]]
runner <- args[[2L]]
res <- file.path(project, "results", "gate2")
w <- new.env(parent = globalenv())
e <- parse(file = runner)
stopifnot(identical(as.list(e[[length(e)]]), list(as.name("main"))))
for (expr in e[-length(e)]) eval(expr, envir = w)
w$wilcox.test <- function(x, y) {
  stopifnot(length(x) == length(y))
  stats::wilcox.test(x, y, paired = TRUE, exact = FALSE, correct = FALSE)
}

features <- read.delim(file.path(res,"zenodo_rna_features.tsv"), check.names = FALSE, na.strings = "NA")
rownames(features) <- features$gene
linked <- read.delim(file.path(res,"zenodo_patient_linkage.tsv"), check.names = FALSE, na.strings = "NA",
                      colClasses = c(patient_id = "character", RNA_T = "character", RNA_NAT = "character"))
source <- read.delim(file.path(res,"candidate_topology_ev_normal_membership.tsv"), check.names = FALSE, na.strings = "NA")
labels <- linked$RNA_T %in% colnames(features) & linked$RNA_NAT %in% colnames(features)
linked <- linked[labels, ]
stopifnot(nrow(linked)==126L, !anyDuplicated(linked$patient_id))
r <- intersect(source$gene, rownames(features))
mat <- as.matrix(features[r, c(linked$RNA_T, linked$RNA_NAT), drop = FALSE])
stopifnot(all(is.finite(mat)), all(mat>=0))
mat <- log2(mat+1)
stopifnot(max(mat) < 35)
s <- source[source$validated_extracellular_topology=="True" &
            source$PSC_EV_ID_detected=="True" & source$stone_EV_ID_detected=="True" &
            source$normal_organs_with_quantification==source$normal_organs_expected, ]
organ <- setNames(source$log2_normal_organ_max,source$gene)
nat <- mat[, linked$RNA_NAT, drop = FALSE]
sd_n <- apply(nat, 1, sd)
sd_n[is.na(sd_n) | sd_n<0.05] <- 0.25
threshold <- pmax(rowMeans(nat)+2*sd_n, apply(nat, 1, median)+1)
native <- w$run_surfaceome_pipeline(
  expr_mat=mat, tumor_samples=linked$RNA_T,normal_samples=linked$RNA_NAT,
  surface_genes=s$gene,organ_max_map=organ,max_combo=4L,n_boot=1000L,is_smoke=FALSE
)
out <- merge(native$candidates,
             data.frame(gene=names(threshold),RNA_NAT_ref_threshold=as.numeric(threshold)),
             by="gene",sort=FALSE)
write.table(out,file.path(res,"W27_paired_native_screen.tsv"),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
comb <- native$combos
if (!ncol(comb)) comb <- data.frame(combo_size=integer(), added_target=character(),target_panel=character(),
                        n_tumors_covered=integer(), n_tumors_total=integer(),cumulative_patient_coverage=double(),
                        boot_cov_ci95_low=double(),boot_cov_ci95_high=double())
write.table(comb,file.path(res,"W27_paired_native_combinations.tsv"),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
cat(sprintf("W27 production body completed. Donor pairs=%d. Native passing targets=%d.\n",nrow(linked),sum(out$passes_quad_safety_window)))
