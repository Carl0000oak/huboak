source("r/benchmarks/00_setup.R")
x <- gerar_cenario("Normal", 100, 42)
tr <- x[1:70]; ev <- x[71:100]
for (m in c("RAW", "OAK-Q", "OAK-Q*", "OAK-S", "ORQ", "SAS", "BoxCox", "YJ")) {
  bnd <- fit_apply(m, tr, ev)
  cat(sprintf("%-8s ok=%s finite=%s inv_finite=%s\n", m, bnd$ok, all(is.finite(bnd$tr)), all(is.finite(bnd$inv_tr))))
}
