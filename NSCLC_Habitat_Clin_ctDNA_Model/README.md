source("inference.R")

# one patient (single row)
new_pt <- data.frame(
  # provide only what you have; strict=TRUE will require all needed terms
  Long = 35,
  ctDNA = 1,
  hab_xxx_H1 = 0.12,
  hab_yyy_H1 = 0.03,
  hab_zzz_H3 = NA
)

res <- infer_fusion_cox(
  newdata = new_pt,
  assets_dir = "C:/code/tutorial/DNA/NSCLC20251202/assets",
  strict = FALSE
)

res$summary
res$absolute
