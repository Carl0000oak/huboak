# Benchmark sem set.seed fixo; registra entropia do lote em run_entropy
run_benchmark_suite <- function(reps = 25L, m_test = 200L, include_synthetic = TRUE, out_dir = "results") {
  # Forca entropia fresca do sistema sem set.seed fixo
  if (exists(".Random.seed", envir = .GlobalEnv)) rm(".Random.seed", envir = .GlobalEnv)
  runif(1L)
  run_entropy <- paste(format(Sys.time(), "%Y%m%dT%H%M%S"), paste(sample.int(1e7, 2L), collapse = "-"), sep = "_")

  scenarios <- if (isTRUE(include_synthetic)) ALL_SCENARIOS else SIMULATED_SCENARIOS
  ns <- c(50L, 100L, 1000L, 10000L)
  rows <- list()
  rt_rows <- list()
  idx <- 1L; rt_idx <- 1L

  for (sc in scenarios) {
    for (n in ns) {
      for (rep in seq_len(reps)) {
        tr <- generate_scenario(sc, n)
        te <- generate_scenario(sc, m_test)

        methods <- list(
          "OAK-Q" = oakq_fit(tr, star = FALSE)$transform,
          "OAK-Q*" = oakq_fit(tr, star = TRUE)$transform,
          "OAK-S (K=9)" = oaks_fit(tr),
          "ORQ" = fit_orq(tr),
          "YJ" = fit_yj_approx(tr),
          "BoxCox" = fit_bc_approx(tr)
        )

        for (mname in names(methods)) {
          res <- tryCatch({
            z <- methods[[mname]](te)
            if (!all(is.finite(z))) stop("nonfinite")
            c(central_err(z), ad_stat(z), shapiro_p(z), 0)
          }, error = function(e) c(NA_real_, NA_real_, NA_real_, 1))

          rows[[idx]] <- data.frame(
            entropy = run_entropy, cenario = sc, n = n, rep = rep, metodo = mname,
            erro_central = res[1], AD = res[2], shapiro_p = res[3], falha = res[4],
            stringsAsFactors = FALSE
          )
          idx <- idx + 1L
        }

        for (star in c(FALSE, TRUE)) {
          q <- oakq_fit(tr, star = star)
          xs <- te[seq_len(min(50L, length(te)))]
          back <- q$inverse(q$transform(xs))
          rt_rows[[rt_idx]] <- data.frame(
            entropy = run_entropy, cenario = sc, n = n, rep = rep, star = star,
            erro_rel_max_ida_volta = roundtrip_rel_err(xs, back),
            stringsAsFactors = FALSE
          )
          rt_idx <- rt_idx + 1L
        }
      }
    }
  }

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(do.call(rbind, rows), file.path(out_dir, "resultados_simulacao_r.csv"), row.names = FALSE)
  utils::write.csv(do.call(rbind, rt_rows), file.path(out_dir, "ida_volta_oakq_r.csv"), row.names = FALSE)
  message("entropy=", run_entropy)
}
