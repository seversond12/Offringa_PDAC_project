# Offringa_score_metric_functions.R
# Author: David Severson
# Purpose: Functions for evaluating doublet and unclassified cells
# Date: 2026-01-20


# Shannon entropy (base 2)
shannon_entropy <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0L) return(NA_real_)
    p <- prop.table(table(x))
    as.numeric(-sum(p * log2(p)))
}

# Purity = max class proportion
purity <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0L) return(NA_real_)
    p <- prop.table(table(x))
    as.numeric(max(p))
}

# Apply a 1-parameter unclassified rule: score < thr OR NA => Unclassified
assign_unclassified <- function(dt,
                                base_class_col = "cell.class.final",
                                score_col = "top1_score",
                                thr,
                                out_col = "class_thr",
                                unclassified_label = "Unclassified") {
    stopifnot(is.data.table(dt))
    req <- c(base_class_col, score_col)
    miss <- setdiff(req, names(dt))
    if (length(miss)) stop("Missing columns: ", paste(miss, collapse = ", "))
    
    dt[, (out_col) := get(base_class_col)]
    dt[is.na(get(score_col)) | get(score_col) < thr, (out_col) := unclassified_label]
    invisible(dt)
}

# Cluster-wise purity/entropy on CLASSIFIED cells only
cluster_metrics_classified <- function(dt,
                                       cluster_col,
                                       class_col,
                                       unclassified_label = "Unclassified") {
    stopifnot(is.data.table(dt))
    
    # totals per cluster (ALL cells)
    dty <- dt[, .(n_total = .N), by = cluster_col]
    
    # classified subset (exclude Unclassified) for metric computations
    dtx <- dt[get(class_col) != unclassified_label & !is.na(get(class_col))]
    
    # metrics per cluster (CLASSIFIED cells)
    dtx_sum <- dtx[, .(
        n_classified = .N,
        entropy = shannon_entropy(get(class_col)),
        purity  = purity(get(class_col))
    ), by = cluster_col]
    
    # join totals + metrics (keep clusters even if n_classified == 0)
    setkeyv(dty, cluster_col)
    setkeyv(dtx_sum, cluster_col)
    out <- dty[dtx_sum]  # left join: totals + metrics
    
    # fill clusters with zero classified cells
    out[is.na(n_classified), `:=`(
        n_classified = 0L,
        entropy = NA_real_,
        purity = NA_real_
    )]
    
    out[, frac_classified := fifelse(n_total > 0, n_classified / n_total, NA_real_)]
    out[, frac_unclassified := 1 - frac_classified]
    
    out[order(get(cluster_col))]
}

# Summarize across clusters (weighted + unweighted) based on classified counts
summarize_cluster_metrics <- function(cm) {
    stopifnot(is.data.table(cm))
    total_n <- sum(cm$n_classified)
    
    cm[, .(
        clusters = .N,
        total_classified = total_n,
        
        entropy_wt = sum(entropy * n_classified, na.rm = TRUE) / total_n,
        purity_wt  = sum(purity  * n_classified, na.rm = TRUE) / total_n,
        
        entropy_mean = mean(entropy, na.rm = TRUE),
        purity_mean  = mean(purity,  na.rm = TRUE)
    )]
}

# Main driver:
# - returns list(summary = ..., cluster = ...)
# - purity/entropy computed AFTER removing Unclassified
purity_entropy_vs_threshold <- function(dt,
                                        cluster_col = "integrated.rpca_clusters_6.4",
                                        base_class_col = "cell.class.final",
                                        score_col = "top1_score",
                                        thr_grid = seq(0, 5, by = 0.1),
                                        unclassified_label = "Unclassified") {
    stopifnot(is.data.table(dt))
    
    summary_list <- vector("list", length(thr_grid))
    cluster_list <- vector("list", length(thr_grid))
    
    total_n_all <- nrow(dt)
    
    for (i in seq_along(thr_grid)) {
        thr <- thr_grid[i]
        
        tmp <- copy(dt)
        assign_unclassified(
            tmp,
            base_class_col = base_class_col,
            score_col = score_col,
            thr = thr,
            out_col = "class_thr",
            unclassified_label = unclassified_label
        )
        
        # overall unclassified stats (on all cells)
        uncls_n <- tmp[class_thr == unclassified_label, .N]
        classified_n <- total_n_all - uncls_n
        
        # cluster metrics (classified only)
        cm <- cluster_metrics_classified(
            tmp,
            cluster_col = cluster_col,
            class_col = "class_thr",
            unclassified_label = unclassified_label
        )
        cm[, thr := thr]
        
        # summary metrics across clusters (classified only)
        sm <- summarize_cluster_metrics(cm)
        
        summary_list[[i]] <- cbind(
            data.table(
                thr = thr,
                total_n = total_n_all,
                classified_n = classified_n,
                classified_frac = classified_n / total_n_all,
                unclassified_n = uncls_n,
                unclassified_frac = uncls_n / total_n_all
            ),
            sm
        )
        
        cluster_list[[i]] <- cm
    }
    
    list(
        summary = rbindlist(summary_list, fill = TRUE),
        cluster = rbindlist(cluster_list, fill = TRUE)
    )
}
