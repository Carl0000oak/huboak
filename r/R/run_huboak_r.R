run_huboak_r <- function(method = "RAW", x_tr = numeric(0), x_ev = numeric(0)) {
  x_tr <- as.numeric(x_tr)
  x_ev <- as.numeric(x_ev)
  if (identical(method, "RAW")) {
    return(list(ok = TRUE, tr = x_tr, ev = x_ev, inv_tr = x_tr))
  }
  if (identical(method, "OAK-Q")) {
    fit <- oakq_fit(x_tr, star = FALSE)
    tr <- fit$transform(x_tr)
    ev <- fit$transform(x_ev)
    return(list(ok = TRUE, tr = tr, ev = ev, inv_tr = fit$inverse(tr)))
  }
  if (identical(method, "OAK-Q*")) {
    fit <- oakq_fit(x_tr, star = TRUE)
    tr <- fit$transform(x_tr)
    ev <- fit$transform(x_ev)
    return(list(ok = TRUE, tr = tr, ev = ev, inv_tr = fit$inverse(tr)))
  }
  if (identical(method, "OAK-S")) {
    fit <- oaks_fit(x_tr)
    tr <- fit(x_tr)
    ev <- fit(x_ev)
    return(list(ok = TRUE, tr = tr, ev = ev, inv_tr = rep(NA_real_, length(tr))))
  }
  stop("Metodo nao suportado no wrapper R puro: ", method)
}
