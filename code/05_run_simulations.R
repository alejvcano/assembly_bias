# Sweep over regimes, bias strengths and replicates.

run_sweep <- function(obj, P) {
  design <- rbindlist(lapply(names(P$betas), function(rg)
    CJ(regime = rg, beta = P$betas[[rg]], rep = seq_len(P$n_rep))))
  design[, run_id := .I]
  design[, seed := P$seed + run_id]

  one <- function(k) {
    g <- design[k]
    r <- run_model(obj, g$regime, g$beta, P, g$seed)
    ss <- cbind(g, snapshot_metrics(r$n_ss, obj))

    ch <- data.table(run_id = g$run_id, t = r$chase_t,
      A = apply(r$chase, 2, assembly_A, a = obj$a),
      mean_a = apply(r$chase, 2, function(x) {
        w <- x * (obj$len >= 2); sum(w * obj$a) / sum(w) }),
      copies = colSums(r$chase[obj$len >= 2, , drop = FALSE]))

    sl <- decay_slopes(r$chase, r$chase_t, obj)
    if (!is.null(sl) && nrow(sl)) sl[, run_id := g$run_id]

    copy <- data.table(run_id = g$run_id, id = which(r$n_ss > 0),
                       n = r$n_ss[r$n_ss > 0])
    list(ss = ss, chase = ch, slopes = sl, copy = copy)
  }

  res <- parallel::mclapply(seq_len(nrow(design)), one,
                            mc.cores = P$n_cores, mc.set.seed = FALSE)
  list(
    design = design,
    steady = rbindlist(lapply(res, `[[`, "ss")),
    chase  = rbindlist(lapply(res, `[[`, "chase")),
    slopes = rbindlist(lapply(res, `[[`, "slopes")),
    copies = rbindlist(lapply(res, `[[`, "copy"))
  )
}

summarise_runs <- function(sim) {
  # change in the copy-weighted mean assembly index of polymers over the chase
  ch <- sim$chase[, .(A0 = A[t == 0], A_end = A[t == max(t)],
                      delta_mean_a = mean_a[t == max(t)] - mean_a[t == 0]),
                  by = run_id]

  # slope of decay rate on assembly index
  gr <- sim$slopes[, .(decay_vs_a = if (.N >= 5) coef(lm(rate ~ a))[2]
                       else NA_real_), by = run_id]

  out <- merge(sim$steady, ch, by = "run_id")
  merge(out, gr, by = "run_id", all.x = TRUE)
}
