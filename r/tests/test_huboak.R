source_all <- function(root = ".") {
  for (f in list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE)) source(f)
}
if (dir.exists("R")) { source_all(".") } else { library(huboak) }

tr <- stats::rnorm(200)
for (star in c(FALSE, TRUE)) {
  fit <- oakq_fit(tr, star = star)
  x <- c(min(tr), 0, NA_real_, max(tr))
  z <- fit$transform(x)
  stopifnot(is.na(z[3]), all(is.finite(z[c(1, 2, 4)])))
  back <- fit$inverse(z)
  stopifnot(is.na(back[3]), roundtrip_rel_err(x[c(1, 2, 4)], back[c(1, 2, 4)]) < 1e-9)
}

const_x <- rep(7.5, 100)
stopifnot(all(is.finite(oakq_fit(const_x)$transform(const_x))))
stopifnot(all(is.finite(oaks_fit(const_x)(const_x))))
message("R tests passed.")
