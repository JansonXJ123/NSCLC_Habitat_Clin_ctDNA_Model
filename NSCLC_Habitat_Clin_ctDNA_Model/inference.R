# ============================================================
# Single-function inference for Hab + Clin + ctDNA + Fusion Cox
# - Minimal, privacy-safe: uses only exported assets (no patient-level training data)
# - Output: LP components + fused LP + absolute risk at 1/2/3y
# ============================================================

infer_fusion_cox <- function(
    newdata,
    assets_dir,
    times_days = c(365, 730, 1095),
    strict = TRUE,
    return_debug = FALSE
) {
  # -----------------------------
  # 0) Basic checks
  # -----------------------------
  if (missing(newdata) || is.null(newdata)) stop("newdata is required.")
  if (!is.data.frame(newdata)) newdata <- as.data.frame(newdata)
  if (nrow(newdata) != 1) stop("newdata must be a single-row data.frame (one patient).")
  if (missing(assets_dir) || !dir.exists(assets_dir)) stop("assets_dir not found: ", assets_dir)
  
  # Helper: safe read
  read_csv_base <- function(path) {
    if (!file.exists(path)) stop("Missing asset: ", path)
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  }
  read_txt_1line <- function(path) {
    if (!file.exists(path)) stop("Missing asset: ", path)
    x <- readLines(path, warn = FALSE)
    x <- x[nzchar(x)]
    if (!length(x)) stop("Empty txt asset: ", path)
    x[1]
  }
  
  # -----------------------------
  # 1) Load minimal assets
  # -----------------------------
  f_top3   <- file.path(assets_dir, "Top3_clusters_terms_perH.txt")
  f_map    <- file.path(assets_dir, "cluster_membership_perH.csv")
  f_med    <- file.path(assets_dir, "full_refit_median_Top3_member_features.csv")
  f_musd   <- file.path(assets_dir, "full_refit_mu_sd_Top3_member_features.csv")
  f_habcox <- file.path(assets_dir, "final_top3clusters_full_coxph_coefficients_perH.csv")
  f_clin   <- file.path(assets_dir, "clin_full_coefs.csv")
  f_ct     <- file.path(assets_dir, "ctdna_full_coefs.csv")
  f_comp   <- file.path(assets_dir, "Hab_ctDNA_Clin_full_cox_components_summary.csv")
  f_s0     <- file.path(assets_dir, "baseline_survival_1y2y3y.csv")
  
  top3_line <- read_txt_1line(f_top3)
  top3_terms <- unlist(strsplit(top3_line, ";", fixed = TRUE))
  top3_terms <- trimws(top3_terms)
  top3_terms <- top3_terms[nzchar(top3_terms)]
  if (length(top3_terms) < 1) stop("Top3 terms not parsed from: ", f_top3)
  
  map_tbl  <- read_csv_base(f_map)
  med_tbl  <- read_csv_base(f_med)
  musd_tbl <- read_csv_base(f_musd)
  habcox   <- read_csv_base(f_habcox)
  clin_tbl <- read_csv_base(f_clin)
  ct_tbl   <- read_csv_base(f_ct)
  comp_tbl <- read_csv_base(f_comp)
  s0_tbl   <- read_csv_base(f_s0)
  
  # -----------------------------
  # 2) Validate columns (robust)
  # -----------------------------
  # cluster membership mapping: we need at least {feature, cluster_label}
  # Your file might have columns: feature, region, cluster_local, rep_feature, cluster_label
  if (!("feature" %in% names(map_tbl))) stop("cluster_membership_perH.csv must contain column 'feature'")
  if (!("cluster_label" %in% names(map_tbl))) {
    # Some versions name it 'term' or 'cluster' — try to infer
    alt <- intersect(names(map_tbl), c("term","cluster","cluster_name","cluster_id"))
    if (length(alt) == 1) {
      names(map_tbl)[names(map_tbl) == alt] <- "cluster_label"
    } else {
      stop("cluster_membership_perH.csv must contain column 'cluster_label' (or an unambiguous alias).")
    }
  }
  
  # median table: {feature, median_full} or {feature, median}
  if (!("feature" %in% names(med_tbl))) stop("full_refit_median_Top3_member_features.csv must contain 'feature'")
  if (!("median" %in% names(med_tbl))) {
    altm <- intersect(names(med_tbl), c("median_full","med","median_train","median_refit"))
    if (length(altm) == 1) {
      names(med_tbl)[names(med_tbl) == altm] <- "median"
    } else {
      stop("Median table must contain 'median' (or an unambiguous alias).")
    }
  }
  
  # mu/sd table: {feature, mu_full, sd_full} or {feature, mu, sd}
  if (!("feature" %in% names(musd_tbl))) stop("full_refit_mu_sd_Top3_member_features.csv must contain 'feature'")
  if (!("mu" %in% names(musd_tbl))) {
    altmu <- intersect(names(musd_tbl), c("mu_full","mu_train","mean","mean_full"))
    if (length(altmu) == 1) names(musd_tbl)[names(musd_tbl) == altmu] <- "mu"
    else stop("Mu/SD table must contain 'mu' (or an unambiguous alias).")
  }
  if (!("sd" %in% names(musd_tbl))) {
    altsd <- intersect(names(musd_tbl), c("sd_full","sd_train","sdv","std","std_full"))
    if (length(altsd) == 1) names(musd_tbl)[names(musd_tbl) == altsd] <- "sd"
    else stop("Mu/SD table must contain 'sd' (or an unambiguous alias).")
  }
  
  # habitat top3 cox coefficients: must include term + HR or beta
  if (!("term" %in% names(habcox))) {
    alt <- intersect(names(habcox), c("cluster","cluster_label","variable"))
    if (length(alt) == 1) names(habcox)[names(habcox) == alt] <- "term"
    else stop("final_top3clusters_full_coxph_coefficients_perH.csv must contain 'term' (or alias).")
  }
  has_beta <- "beta" %in% names(habcox)
  has_HR   <- "HR" %in% names(habcox)
  if (!has_beta && has_HR) {
    habcox$beta <- log(as.numeric(habcox$HR))
    has_beta <- TRUE
  }
  if (!has_beta) stop("Habitat coef table must contain 'beta' or 'HR'.")
  
  # clin/ctDNA: must contain term,beta
  for (tbl_name in c("clin_tbl","ct_tbl")) {
    tbl <- get(tbl_name)
    if (!all(c("term","beta") %in% names(tbl))) {
      stop(tbl_name, " must contain columns: term, beta")
    }
  }
  
  # fusion components summary: we need beta scaling for LP_hab / LP_clin / LP_ctdna
  # Accept common naming variants.
  # We will extract first matching numeric values.
  get_first_numeric <- function(df, candidates) {
    hit <- intersect(names(df), candidates)
    if (!length(hit)) return(NA_real_)
    x <- suppressWarnings(as.numeric(df[[hit[1]]][1]))
    x
  }
  beta_hab  <- get_first_numeric(comp_tbl, c("beta_hab","beta_Hab","beta_habitat","beta_component_hab"))
  beta_clin <- get_first_numeric(comp_tbl, c("beta_clin","beta_Clin","beta_clinical","beta_component_clin"))
  beta_ct   <- get_first_numeric(comp_tbl, c("beta_ctdna","beta_ctDNA","beta_ct","beta_component_ctdna"))
  intercept <- get_first_numeric(comp_tbl, c("intercept","beta0","b0"))
  
  # If fusion used a Cox on components without explicit intercept, set to 0
  if (!is.finite(intercept)) intercept <- 0
  
  if (!is.finite(beta_hab) || !is.finite(beta_clin) || !is.finite(beta_ct)) {
    msg <- paste0(
      "Cannot find component betas in Hab_ctDNA_Clin_full_cox_components_summary.csv.\n",
      "Need columns like beta_hab / beta_clin / beta_ctdna (or obvious aliases)."
    )
    if (strict) stop(msg) else warning(msg)
  }
  
  # baseline survival table: must contain t_day and S0
  if (!("t_day" %in% names(s0_tbl))) {
    # allow 'time'/'t' as alias
    alt <- intersect(names(s0_tbl), c("time","t","days","t_days"))
    if (length(alt) == 1) names(s0_tbl)[names(s0_tbl) == alt] <- "t_day"
    else stop("baseline_survival_1y2y3y.csv must contain 't_day' (or alias).")
  }
  if (!("S0" %in% names(s0_tbl))) {
    alt <- intersect(names(s0_tbl), c("surv","s0","S_0","baseline_survival"))
    if (length(alt) == 1) names(s0_tbl)[names(s0_tbl) == alt] <- "S0"
    else stop("baseline_survival_1y2y3y.csv must contain 'S0' (or alias).")
  }
  
  # -----------------------------
  # 3) Build Habitat LP from member features (median -> zscore -> cluster mean -> beta)
  # -----------------------------
  # Collect member features for the chosen clusters
  map_top3 <- map_tbl[map_tbl$cluster_label %in% top3_terms, , drop = FALSE]
  if (nrow(map_top3) == 0) stop("No mapping rows for Top3 clusters in cluster_membership_perH.csv")
  
  member_features <- unique(map_top3$feature)
  member_features <- member_features[nzchar(member_features)]
  if (!length(member_features)) stop("No member features parsed for Top3 clusters.")
  
  # Align median/mu/sd for those member features
  med_sub  <- med_tbl[med_tbl$feature %in% member_features, c("feature","median"), drop = FALSE]
  musd_sub <- musd_tbl[musd_tbl$feature %in% member_features, c("feature","mu","sd"), drop = FALSE]
  
  # Strict mode: require all member features to have params
  miss_med  <- setdiff(member_features, med_sub$feature)
  miss_musd <- setdiff(member_features, musd_sub$feature)
  if (strict && (length(miss_med) || length(miss_musd))) {
    stop("Missing preprocessing params for member features.\n",
         "Missing median for: ", paste(miss_med, collapse=", "), "\n",
         "Missing mu/sd for: ", paste(miss_musd, collapse=", "))
  }
  
  # Extract the patient's raw member feature vector (allow absent columns as NA)
  x_raw <- setNames(rep(NA_real_, length(member_features)), member_features)
  for (fn in member_features) {
    if (fn %in% names(newdata)) x_raw[fn] <- suppressWarnings(as.numeric(newdata[[fn]]))
  }
  
  # Median impute (using exported medians)
  med_vec <- setNames(med_sub$median, med_sub$feature)
  for (fn in names(x_raw)) {
    if (!is.finite(x_raw[fn])) {
      if (fn %in% names(med_vec) && is.finite(med_vec[fn])) x_raw[fn] <- med_vec[fn]
    }
  }
  
  # Z-score using exported mu/sd
  mu_vec <- setNames(musd_sub$mu, musd_sub$feature)
  sd_vec <- setNames(musd_sub$sd, musd_sub$feature)
  sd_vec[!is.finite(sd_vec) | sd_vec == 0] <- 1
  
  x_z <- x_raw
  for (fn in names(x_z)) {
    if (is.finite(x_z[fn]) && fn %in% names(mu_vec) && fn %in% names(sd_vec)) {
      x_z[fn] <- (x_z[fn] - mu_vec[fn]) / sd_vec[fn]
    } else {
      x_z[fn] <- NA_real_
    }
  }
  
  # Compute cluster scores: mean of z-scored member features per cluster
  cluster_scores <- setNames(rep(NA_real_, length(top3_terms)), top3_terms)
  for (cl in top3_terms) {
    feats_cl <- map_top3$feature[map_top3$cluster_label == cl]
    feats_cl <- unique(feats_cl)
    vals <- x_z[feats_cl]
    vals <- vals[is.finite(vals)]
    if (length(vals) > 0) cluster_scores[cl] <- mean(vals)
  }
  
  # Ensure all cluster_scores exist if strict
  if (strict) {
    miss_cl <- names(cluster_scores)[!is.finite(cluster_scores)]
    if (length(miss_cl)) {
      stop("Cannot compute cluster scores for: ", paste(miss_cl, collapse=", "),
           "\n(Usually because required member features are missing in newdata.)")
    }
  }
  
  # Habitat cluster betas
  hab_beta_tbl <- habcox[habcox$term %in% top3_terms, c("term","beta"), drop = FALSE]
  if (nrow(hab_beta_tbl) < length(top3_terms) && strict) {
    missb <- setdiff(top3_terms, hab_beta_tbl$term)
    stop("Missing cluster betas for: ", paste(missb, collapse=", "))
  }
  hab_beta <- setNames(hab_beta_tbl$beta, hab_beta_tbl$term)
  
  # LP_hab = sum(beta_cluster * score_cluster)
  LP_hab <- 0
  for (cl in top3_terms) {
    b <- hab_beta[cl]
    s <- cluster_scores[cl]
    if (is.finite(b) && is.finite(s)) LP_hab <- LP_hab + b * s
  }
  
  # -----------------------------
  # 4) Clin LP and ctDNA LP (simple linear terms)
  # -----------------------------
  # Clin
  LP_clin <- 0
  for (i in seq_len(nrow(clin_tbl))) {
    term <- as.character(clin_tbl$term[i])
    b    <- suppressWarnings(as.numeric(clin_tbl$beta[i]))
    x    <- NA_real_
    if (term %in% names(newdata)) x <- suppressWarnings(as.numeric(newdata[[term]]))
    if (!is.finite(x)) {
      if (strict) stop("Missing clin term in newdata: ", term)
      next
    }
    LP_clin <- LP_clin + b * x
  }
  
  # ctDNA
  LP_ct <- 0
  for (i in seq_len(nrow(ct_tbl))) {
    term <- as.character(ct_tbl$term[i])
    b    <- suppressWarnings(as.numeric(ct_tbl$beta[i]))
    x    <- NA_real_
    if (term %in% names(newdata)) x <- suppressWarnings(as.numeric(newdata[[term]]))
    if (!is.finite(x)) {
      if (strict) stop("Missing ctDNA term in newdata: ", term)
      next
    }
    LP_ct <- LP_ct + b * x
  }
  
  # -----------------------------
  # 5) Fusion LP and absolute risk at times_days
  # -----------------------------
  LP_fusion <- intercept + beta_hab * LP_hab + beta_clin * LP_clin + beta_ct * LP_ct
  
  # baseline survival lookup
  s0_tbl$t_day <- suppressWarnings(as.numeric(s0_tbl$t_day))
  s0_tbl$S0    <- suppressWarnings(as.numeric(s0_tbl$S0))
  s0_tbl <- s0_tbl[is.finite(s0_tbl$t_day) & is.finite(s0_tbl$S0), , drop=FALSE]
  
  # For each requested time, find exact match; if not found, do linear interpolation on log(-log(S0)) scale (stable)
  get_S0_at <- function(t) {
    if (t %in% s0_tbl$t_day) return(s0_tbl$S0[match(t, s0_tbl$t_day)][1])
    # interpolate if possible
    ord <- order(s0_tbl$t_day)
    tt <- s0_tbl$t_day[ord]; ss <- s0_tbl$S0[ord]
    if (length(tt) < 2) return(NA_real_)
    if (t < min(tt) || t > max(tt)) return(NA_real_)
    
    # complementary log-log transform: g(S)=log(-log(S))
    g <- function(S) log(-log(pmin(pmax(S, 1e-12), 1 - 1e-12)))
    ig <- function(z) exp(-exp(z))
    
    z <- approx(x = tt, y = g(ss), xout = t, rule = 1)$y
    ig(z)
  }
  
  S0_vec <- sapply(times_days, get_S0_at)
  # S(t|x)=S0(t) ^ exp(LP)
  S_vec  <- S0_vec ^ exp(LP_fusion)
  risk_vec <- 1 - S_vec
  
  out <- data.frame(
    LP_hab   = as.numeric(LP_hab),
    LP_clin  = as.numeric(LP_clin),
    LP_ctdna = as.numeric(LP_ct),
    LP_fusion= as.numeric(LP_fusion),
    stringsAsFactors = FALSE
  )
  
  abs_tbl <- data.frame(
    t_day  = as.numeric(times_days),
    t_year = as.numeric(times_days) / 365,
    S0     = as.numeric(S0_vec),
    S      = as.numeric(S_vec),
    Risk   = as.numeric(risk_vec),
    stringsAsFactors = FALSE
  )
  
  if (!return_debug) {
    return(list(summary = out, absolute = abs_tbl))
  } else {
    dbg <- list(
      top3_terms = top3_terms,
      member_features = member_features,
      cluster_scores = cluster_scores,
      hab_beta = hab_beta,
      fusion_components = list(beta_hab=beta_hab, beta_clin=beta_clin, beta_ctdna=beta_ct, intercept=intercept),
      used_assets = list(
        Top3=f_top3, map=f_map, median=f_med, mu_sd=f_musd, habcox=f_habcox,
        clin=f_clin, ctdna=f_ct, fusion=f_comp, baseline=f_s0
      )
    )
    return(list(summary = out, absolute = abs_tbl, debug = dbg))
  }
}
