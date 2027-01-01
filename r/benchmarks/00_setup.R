suppressPackageStartupMessages({
  library(reticulate)
  has_bestnorm <- requireNamespace("bestNormalize", quietly = TRUE)
  has_cellwise <- requireNamespace("cellWise", quietly = TRUE)
})

achar_python <- function() {
  candidatos <- c(
    Sys.getenv("RETICULATE_PYTHON", ""),
    file.path(Sys.getenv("LOCALAPPDATA", ""), "Programs/Python/Python312/python.exe"),
    Sys.which("python"),
    Sys.which("python3")
  )
  candidatos <- unique(candidatos[nzchar(candidatos)])
  for (py in candidatos) {
    if (!file.exists(py)) next
    out <- tryCatch(
      suppressWarnings(system2(py, c("-c", shQuote("import huboak; print(huboak.__version__)")), stdout = TRUE, stderr = TRUE)),
      error = function(e) character(0)
    )
    if (any(grepl("0\\.2\\.2", trimws(out)))) return(normalizePath(py, winslash = "/", mustWork = TRUE))
  }
  stop("Python com huboak==0.2.2 nao encontrado. Defina RETICULATE_PYTHON.")
}

PY <- achar_python()
Sys.setenv(RETICULATE_PYTHON = PY)
use_python(PY, required = TRUE)

huboak <- import("huboak")
np     <- import("numpy")
CENARIOS <- as.character(py_to_r(huboak$ALL_SCENARIOS))

py_eval_1d <- function(fn, x) {
  arr <- np$asarray(as.numeric(x), dtype = "float64")
  as.numeric(py_to_r(fn(arr)))
}

inversa_numerica_py <- function(fn, y, x_ref) {
  y <- as.numeric(y)
  out <- rep(NA_real_, length(y))
  rng <- range(as.numeric(x_ref), finite = TRUE)
  span <- max(diff(rng), 1e-6)
  lo0 <- rng[1] - 5 * span
  hi0 <- rng[2] + 5 * span
  for (i in seq_along(y)) {
    if (!is.finite(y[i])) next
    g <- function(xv) py_eval_1d(fn, xv)[1] - y[i]
    out[i] <- tryCatch(
      uniroot(g, interval = c(lo0, hi0), extendInt = "yes", tol = 1e-11, maxiter = 200)$root,
      error = function(e) NA_real_
    )
  }
  out
}

fit_apply <- function(method, x_tr, x_ev) {
  x_tr <- as.numeric(x_tr); x_ev <- as.numeric(x_ev)
  x_tr_py <- np$asarray(x_tr, dtype = "float64")
  x_ev_py <- np$asarray(x_ev, dtype = "float64")
  tryCatch({
    if (method == "RAW") return(list(ok = TRUE, tr = x_tr, ev = x_ev, inv_tr = x_tr))
    if (method %in% c("OAK-Q", "OAK-Q*", "OAK-S")) {
      obj <- switch(method,
        "OAK-Q"  = huboak$OAKQ(x_tr_py, star = FALSE),
        "OAK-Q*" = huboak$OAKQ(x_tr_py, star = TRUE),
        "OAK-S"  = huboak$OAKS(x_tr_py)
      )
      tr <- as.numeric(py_to_r(obj$transform(x_tr_py)))
      ev <- as.numeric(py_to_r(obj$transform(x_ev_py)))
      inv_tr <- as.numeric(py_to_r(obj$inverse(np$asarray(tr, dtype = "float64"))))
      return(list(ok = TRUE, tr = tr, ev = ev, inv_tr = inv_tr))
    }
    if (method == "ORQ") {
      if (!has_bestnorm) stop("bestNormalize nao instalado")
      obj <- bestNormalize::orderNorm(x_tr, warn = FALSE)
      tr <- as.numeric(predict(obj, newdata = x_tr))
      ev <- as.numeric(predict(obj, newdata = x_ev))
      inv_tr <- as.numeric(predict(obj, newdata = tr, inverse = TRUE))
      return(list(ok = TRUE, tr = tr, ev = ev, inv_tr = inv_tr))
    }
    if (method %in% c("SAS", "BoxCox", "YJ")) {
      fn <- switch(method,
        "SAS"    = huboak$fit_shash(x_tr_py),
        "BoxCox" = huboak$fit_bc(x_tr_py),
        "YJ"     = huboak$fit_yj(x_tr_py)
      )
      tr <- py_eval_1d(fn, x_tr)
      ev <- py_eval_1d(fn, x_ev)
      inv_tr <- inversa_numerica_py(fn, tr, x_tr)
      return(list(ok = TRUE, tr = tr, ev = ev, inv_tr = inv_tr))
    }
    if (method == "RewML") {
      if (!has_cellwise) stop("cellWise nao instalado")
      est <- cellWise::estTransfo(x_tr, type = "YJ")
      tr <- as.numeric(cellWise::transfo(x_tr, est)$Y)
      ev <- as.numeric(cellWise::transfo(x_ev, est)$Y)
      return(list(ok = TRUE, tr = tr, ev = ev, inv_tr = rep(NA_real_, length(tr))))
    }
    stop("Metodo desconhecido: ", method)
  }, error = function(e) {
    list(ok = FALSE, erro = conditionMessage(e), tr = rep(NA_real_, length(x_tr)), ev = rep(NA_real_, length(x_ev)), inv_tr = rep(NA_real_, length(x_tr)))
  })
}

gerar_cenario <- function(nome, n, seed) {
  rng <- np$random$default_rng(as.integer(seed))
  as.numeric(py_to_r(huboak$generate_scenario(nome, as.integer(n), rng)))
}
