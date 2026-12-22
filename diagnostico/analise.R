# EXPLORATÓRIO — análises D1–D6 do diagnóstico do piloto 1. Saídas: diagnostico/out/*.csv, *.png e diagnostico/tabelas.md
# Uso: Rscript diagnostico/analise.R   (roda sobre os refits já salvos em diagnostico/fits/)
source("diagnostico/lib.R")
dir.create("diagnostico/out", showWarnings = FALSE)
md <- character(0)
emit <- function(...) md <<- c(md, paste0(...))
mdtab <- function(df, digits = 3) {
  df <- as.data.frame(df)
  fmt <- function(x) if (is.numeric(x)) ifelse(is.na(x), "", format(round(x, digits), trim = TRUE, nsmall = 0)) else ifelse(is.na(x), "", as.character(x))
  cells <- lapply(df, fmt)
  c(paste0("| ", paste(names(df), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    vapply(seq_len(nrow(df)), function(i) paste0("| ", paste(vapply(cells, `[`, "", i), collapse = " | "), " |"), ""))
}
save_tab <- function(df, name) { write.csv(df, file.path("diagnostico/out", paste0(name, ".csv")), row.names = FALSE); df }

# ---- CSVs do piloto (braço 2, M3) -----------------------------------------------------------------------------------
d <- do.call(rbind, lapply(list.files("results/pilot", pattern = "^arm2_rep.*csv$", full.names = TRUE), read.csv, stringsAsFactors = FALSE))
m3 <- d[d$method == "M3", ]
base <- m3[m3$estimand == "mu_beta", ]; base <- base[order(base$rep), ]
sel <- read.csv("diagnostico/selecao.csv", stringsAsFactors = FALSE)

# ---- refits ---------------------------------------------------------------------------------------------------------
fs <- list.files("diagnostico/fits", pattern = "rds$", full.names = TRUE)
L <- lapply(fs, readRDS); L <- Filter(function(x) isTRUE(x$ok), L)
cat("refits carregados:", length(L), "\n")
rowfit <- function(x) {
  s <- x$summary; sl <- function(v, col) s[[col]][s$variable == v]
  r <- data.frame(grupo = x$grupo, rep = x$rep, off = x$seed_offset, scheme = x$scheme, n_signals = x$n_signals, n_occ = x$n_occ,
                  converged_loc = x$converged_loc, n_div = x$n_div, frac_div = x$frac_div, max_rhat_pop = x$max_rhat_pop, runtime_s = x$runtime_s)
  for (v in LOC_PARS) { r[[paste0("rhat_", v)]] <- sl(v, "rhat"); r[[paste0("essb_", v)]] <- sl(v, "ess_bulk"); r[[paste0("esst_", v)]] <- sl(v, "ess_tail") }
  for (v in POP_PARS_D) r[[paste0("mean_", v)]] <- sl(v, "mean")
  r
}
F <- do.call(rbind, lapply(L, rowfit)); F <- F[order(F$grupo, F$rep, F$off), ]
if (is.null(F) || !nrow(F)) { writeLines("sem refits", "diagnostico/tabelas.md"); quit() }
fmt_set <- function(v) if (length(v)) paste(sub("mu_", "", v), collapse = ",") else ""
F$cond_div <- F$frac_div > 0.005
F$rhat_pars <- vapply(seq_len(nrow(F)), function(i) fmt_set(LOC_PARS[unlist(F[i, paste0("rhat_", LOC_PARS)]) > 1.01]), "")
F$essb_pars <- vapply(seq_len(nrow(F)), function(i) fmt_set(LOC_PARS[unlist(F[i, paste0("essb_", LOC_PARS)]) < 400]), "")
F$esst_pars <- vapply(seq_len(nrow(F)), function(i) fmt_set(LOC_PARS[unlist(F[i, paste0("esst_", LOC_PARS)]) < 400]), "")
F$cond_rhat <- nzchar(F$rhat_pars); F$cond_ess <- nzchar(F$essb_pars) | nzchar(F$esst_pars)
# consistência: a regra reimplementada == nenhuma condição violada
stopifnot(all(F$converged_loc == !(F$cond_div | F$cond_rhat | F$cond_ess)))
F$classe <- ifelse(F$converged_loc, "passa",
  ifelse(F$cond_div & !F$cond_ess & !F$cond_rhat, "só divergências",
  ifelse(!F$cond_div & F$cond_ess & !F$cond_rhat, "só ESS",
  ifelse(!F$cond_div & !F$cond_ess & F$cond_rhat, "só R-hat", "misto"))))
save_tab(F, "refits_resumo")

# ---- D1 -------------------------------------------------------------------------------------------------------------
emit("## D1 — Reprodutibilidade da falha (FALHAS: 2 refits por base)")
fal <- F[F$grupo == "FALHA", ]
d1 <- do.call(rbind, lapply(split(fal, fal$rep), function(g) data.frame(rep = g$rep[1], scheme = g$scheme[1],
  refit_orig = if (any(g$off == 0)) c("falha", "passa")[g$converged_loc[g$off == 0] + 1] else NA,
  refit_mais1000 = if (any(g$off == 1000)) c("falha", "passa")[g$converged_loc[g$off == 1000] + 1] else NA,
  n_refits = nrow(g), n_falha = sum(!g$converged_loc), classes = paste(g$classe[order(g$off)], collapse = " / "))))
save_tab(d1, "D1_por_base")
comp <- d1[d1$n_refits == 2, ]
d1s <- data.frame(`falhas em ambos os refits` = sum(comp$n_falha == 2), `falha em exatamente 1` = sum(comp$n_falha == 1),
                  `passa em ambos` = sum(comp$n_falha == 0), `bases com 2 refits` = nrow(comp), check.names = FALSE)
save_tab(d1s, "D1_resumo")
ctl <- F[F$grupo == "CONTROLE", ]
d1c <- data.frame(grupo = c("FALHAS (refit semente original)", "FALHAS (refit semente+1000)", "CONTROLES (refit semente original)"),
  n = c(sum(fal$off == 0), sum(fal$off == 1000), nrow(ctl)),
  n_falha_loc = c(sum(!fal$converged_loc[fal$off == 0]), sum(!fal$converged_loc[fal$off == 1000]), sum(!ctl$converged_loc)))
d1c$prop_falha <- d1c$n_falha_loc / d1c$n
save_tab(d1c, "D1_taxas")
emit("Por base (falha = regra de localização violada no refit):"); emit(""); md <- c(md, mdtab(d1)); emit("")
emit("Resumo: "); emit(""); md <- c(md, mdtab(d1s)); emit(""); md <- c(md, mdtab(d1c)); emit("")
emit("Nota: o refit com a semente original reproduz o CSV do piloto bit a bit (verificado nas 25 FALHAS e 10 CONTROLES: mesmo veredito, mesmo n_div, mesmo R-hat máx), logo 25/25 e 0/10 NÃO são evidência independente; o teste independente é o refit com semente+1000.")
emit("")

# ---- D2 -------------------------------------------------------------------------------------------------------------
emit("## D2 — Causa por refit (condição violada e parâmetro de localização)")
d2 <- F[, c("grupo", "rep", "off", "scheme", "classe", "n_div", "rhat_pars", "essb_pars", "esst_pars", "rhat_mu_beta", "rhat_mu_alpha", "rhat_mu_logdelta",
            "essb_mu_beta", "essb_mu_alpha", "essb_mu_logdelta", "esst_mu_beta", "esst_mu_alpha", "esst_mu_logdelta")]
save_tab(d2, "D2_por_refit")
tb <- as.data.frame(table(grupo = F$grupo, classe = F$classe)); save_tab(tb, "D2_contagem_classe")
emit("Contagem por classe:"); emit("")
tw <- reshape(tb, idvar = "grupo", timevar = "classe", direction = "wide"); names(tw) <- sub("Freq\\.", "", names(tw)); md <- c(md, mdtab(tw)); emit("")
cond_cnt <- do.call(rbind, lapply(split(F, F$grupo), function(g) data.frame(grupo = g$grupo[1], n = nrow(g),
  `div>0.5%` = sum(g$cond_div), `R-hat>1.01 (qualquer loc)` = sum(g$cond_rhat), `ESS (qualquer loc)` = sum(g$cond_ess),
  `ESS bulk<400` = sum(nzchar(g$essb_pars)), `ESS tail<400` = sum(nzchar(g$esst_pars)), check.names = FALSE)))
save_tab(cond_cnt, "D2_condicoes"); md <- c(md, mdtab(cond_cnt)); emit("")
pc <- do.call(rbind, lapply(split(F, F$grupo), function(g) data.frame(grupo = g$grupo[1],
  param = LOC_PARS, n_rhat = sapply(LOC_PARS, function(v) sum(g[[paste0("rhat_", v)]] > 1.01)),
  n_essb = sapply(LOC_PARS, function(v) sum(g[[paste0("essb_", v)]] < 400)), n_esst = sapply(LOC_PARS, function(v) sum(g[[paste0("esst_", v)]] < 400)),
  min_essb = sapply(LOC_PARS, function(v) min(g[[paste0("essb_", v)]])), min_esst = sapply(LOC_PARS, function(v) min(g[[paste0("esst_", v)]])),
  max_rhat = sapply(LOC_PARS, function(v) max(g[[paste0("rhat_", v)]])))))
rownames(pc) <- NULL; save_tab(pc, "D2_por_parametro"); emit("Violações por parâmetro de localização:"); emit(""); md <- c(md, mdtab(pc)); emit("")

# ---- D3 / D4: draws e cadeias ----------------------------------------------------------------------------------------
key <- function(x) sprintf("%s_rep%03d_s%d", x$grupo, x$rep, x$seed_offset)
names(L) <- vapply(L, key, "")
getdraws <- function(x) { a <- x$draws; v <- dimnames(a)[[3]]
  M <- do.call(rbind, lapply(seq_len(dim(a)[2]), function(c) { m <- matrix(a[, c, ], ncol = dim(a)[3], dimnames = list(NULL, v)); data.frame(chain = c, iter = seq_len(nrow(m)), m, check.names = FALSE) }))
  M$div <- as.vector(x$divergent); M$treedepth <- as.vector(x$treedepth)
  ld <- as.matrix(M[, paste0("logdelta_p[", 1:10, "]")]); M$ld_min <- apply(ld, 1, min); M$ld_max <- apply(ld, 1, max); M }
D <- lapply(L, getdraws)

emit("## D3 — Geometria das divergências")
withdiv <- names(D)[vapply(D, function(m) any(m$div == 1), TRUE)]
vars3 <- c("tau_logdelta", "rho", "tau_alpha", "tau_beta", "mu_logdelta", "ld_min", "ld_max")
if (length(withdiv)) {
  d3 <- do.call(rbind, lapply(withdiv, function(k) { m <- D[[k]]
    do.call(rbind, lapply(vars3, function(v) { a <- m[[v]][m$div == 1]; b <- m[[v]][m$div == 0]
      data.frame(fit = k, var = v, n_div = length(a), div_mean = mean(a), nondiv_mean = mean(b), div_q10 = quantile(a, .1, names = FALSE), div_q50 = median(a), div_q90 = quantile(a, .9, names = FALSE),
                 nondiv_q10 = quantile(b, .1, names = FALSE), nondiv_q50 = median(b), nondiv_q90 = quantile(b, .9, names = FALSE),
                 pctile_div_in_nondiv = mean(b <= mean(a))) })) }))
  save_tab(d3, "D3_divergentes_vs_nao_por_fit")
  # agregado: diferença padronizada (média div − média não-div)/sd não-div, por fit, resumida entre fits
  d3$z <- NA_real_
  for (i in seq_len(nrow(d3))) { m <- D[[d3$fit[i]]]; sdv <- sd(m[[d3$var[i]]][m$div == 0]); d3$z[i] <- (d3$div_mean[i] - d3$nondiv_mean[i]) / sdv }
  agg <- do.call(rbind, lapply(vars3, function(v) { z <- d3$z[d3$var == v]
    data.frame(var = v, n_fits_com_div = length(z), mediana_dz = median(z), q25_dz = quantile(z, .25, names = FALSE), q75_dz = quantile(z, .75, names = FALSE),
               n_fits_dz_neg = sum(z < 0), n_fits_dz_pos = sum(z > 0)) }))
  save_tab(agg, "D3_resumo_dz")
  emit("Diferença padronizada dz = (média das draws divergentes − média das não divergentes) / SD das não divergentes, por ajuste com divergências (n = ", length(withdiv), "); ld_min/ld_max = mínimo/máximo de log delta_p entre as 10 primeiras pessoas, por draw.")
  emit(""); md <- c(md, mdtab(agg)); emit("")
  # funil: fração das divergências em draws com tau_logdelta abaixo do quantil 10% (do ajuste) e correlação divergente~tau
  fun <- do.call(rbind, lapply(withdiv, function(k) { m <- D[[k]]; q10 <- quantile(m$tau_logdelta, .1); q25 <- quantile(m$tau_logdelta, .25)
    data.frame(fit = k, n_div = sum(m$div), frac_div_tau_q10 = mean(m$tau_logdelta[m$div == 1] <= q10), frac_div_tau_q25 = mean(m$tau_logdelta[m$div == 1] <= q25),
               cor_div_logtau = cor(m$div, log(m$tau_logdelta)), cor_div_rho = cor(m$div, m$rho), cor_div_tau_alpha = cor(m$div, m$tau_alpha), cor_div_ldmax = cor(m$div, m$ld_max), cor_div_ldmin = cor(m$div, m$ld_min)) }))
  save_tab(fun, "D3_funil_por_fit")
  fs_ <- data.frame(medida = c("fração das div. com tau_logdelta ≤ q10 do ajuste (esperado sob nulo: 0.10)", "fração das div. com tau_logdelta ≤ q25 (nulo: 0.25)", "cor(div, log tau_logdelta)", "cor(div, rho)", "cor(div, tau_alpha)", "cor(div, ld_max)", "cor(div, ld_min)"),
    mediana = c(median(fun$frac_div_tau_q10), median(fun$frac_div_tau_q25), median(fun$cor_div_logtau), median(fun$cor_div_rho), median(fun$cor_div_tau_alpha), median(fun$cor_div_ldmax), median(fun$cor_div_ldmin)),
    min = c(min(fun$frac_div_tau_q10), min(fun$frac_div_tau_q25), min(fun$cor_div_logtau), min(fun$cor_div_rho), min(fun$cor_div_tau_alpha), min(fun$cor_div_ldmax), min(fun$cor_div_ldmin)),
    max = c(max(fun$frac_div_tau_q10), max(fun$frac_div_tau_q25), max(fun$cor_div_logtau), max(fun$cor_div_rho), max(fun$cor_div_tau_alpha), max(fun$cor_div_ldmax), max(fun$cor_div_ldmin)))
  emit("Sinal de funil (entre ", length(withdiv), " ajustes com divergências):"); emit(""); md <- c(md, mdtab(fs_)); emit("")
} else emit("Nenhum refit teve divergências.\n")

# correlações entre pares (todas as draws pós-warmup, por ajuste; mediana entre ajustes FALHA e CONTROLE)
pv <- c("mu_beta", "mu_alpha", "mu_logdelta", "tau_beta", "tau_alpha", "tau_logdelta", "rho")
cors <- do.call(rbind, lapply(names(D), function(k) { cm <- cor(D[[k]][, pv]); idx <- which(upper.tri(cm), arr.ind = TRUE)
  data.frame(fit = k, grupo = L[[k]]$grupo, par = paste(pv[idx[, 1]], pv[idx[, 2]], sep = " ~ "), r = cm[idx]) }))
save_tab(cors, "D3_cor_pares_por_fit")
cs <- do.call(rbind, lapply(split(cors, cors$par), function(g) data.frame(par = g$par[1], mediana_FALHA = median(g$r[g$grupo == "FALHA"]), mediana_CONTROLE = if (any(g$grupo == "CONTROLE")) median(g$r[g$grupo == "CONTROLE"]) else NA,
  max_abs_FALHA = max(abs(g$r[g$grupo == "FALHA"])))))
cs <- cs[order(-abs(cs$mediana_FALHA)), ]; rownames(cs) <- NULL; save_tab(cs, "D3_cor_pares_resumo")
emit("Correlações posteriores entre pares (mediana entre ajustes; 21 pares, ordenados por |mediana FALHA|, top 8):"); emit(""); md <- c(md, mdtab(head(cs, 8))); emit("")

# gráficos de pares: 3 FALHAS representativas (mais divergências; mediana de divergências; sem divergências) + 1 CONTROLE
pick <- function(g, which) { g <- g[order(g$n_div), ]; switch(which, max = tail(g, 1), mid = g[ceiling(nrow(g) / 2), ], zero = g[g$n_div == 0, ][1, ]) }
fo <- F[F$grupo == "FALHA" & F$off == 0, ]
reps <- list(pick(fo, "max"), pick(fo, "mid"), if (any(fo$n_div == 0 & !fo$converged_loc)) pick(fo[fo$n_div == 0, ], "zero") else NULL)
co <- F[F$grupo == "CONTROLE", ]; if (nrow(co)) reps[[length(reps) + 1]] <- pick(co, "mid")
reps <- Filter(Negate(is.null), reps); reps <- reps[!duplicated(vapply(reps, function(r) paste(r$grupo, r$rep, r$off), ""))]
for (r in reps) {
  k <- sprintf("%s_rep%03d_s%d", r$grupo, r$rep, r$off); m <- D[[k]]
  png(sprintf("diagnostico/out/pairs_%s.png", k), width = 1400, height = 1400, res = 110)
  cols <- ifelse(m$div == 1, "red", adjustcolor("black", 0.15)); ord <- order(m$div)
  pairs(m[ord, c(pv, "ld_min", "ld_max")], col = cols[ord], pch = ifelse(m$div[ord] == 1, 19, 20), cex = ifelse(m$div[ord] == 1, 0.7, 0.3), gap = 0.2,
        main = sprintf("EXPLORATÓRIO %s rep %d (semente +%d): n_div=%d, converged_loc=%s [vermelho = divergente]", r$grupo, r$rep, r$off, r$n_div, r$converged_loc), cex.main = 0.8)
  dev.off()
}
emit("Gráficos de pares (vermelho = draw divergente): ", paste(sprintf("`pairs_%s_rep%03d_s%d.png`", sapply(reps, `[[`, "grupo"), sapply(reps, `[[`, "rep"), sapply(reps, `[[`, "off")), collapse = ", "), " em `diagnostico/out/`.")
emit("")

emit("## D4 — Cadeias (step size, E-BFMI, divergências, treedepth por cadeia)")
ch <- do.call(rbind, lapply(L, function(x) cbind(data.frame(fit = key(x), grupo = x$grupo, rep = x$rep, off = x$seed_offset, converged_loc = x$converged_loc), x$chain)))
rownames(ch) <- NULL
# desvio de cadeia: |média da cadeia − média geral| / SD geral para mu_logdelta, tau_logdelta, mu_alpha
dev <- do.call(rbind, lapply(names(D), function(k) { m <- D[[k]]
  do.call(rbind, lapply(1:4, function(c) data.frame(fit = k, chain = c, dev_mu_logdelta = (mean(m$mu_logdelta[m$chain == c]) - mean(m$mu_logdelta)) / sd(m$mu_logdelta),
    dev_tau_logdelta = (mean(m$tau_logdelta[m$chain == c]) - mean(m$tau_logdelta)) / sd(m$tau_logdelta), dev_mu_alpha = (mean(m$mu_alpha[m$chain == c]) - mean(m$mu_alpha)) / sd(m$mu_alpha)))) }))
ch <- merge(ch, dev, by = c("fit", "chain")); ch <- ch[order(ch$grupo, ch$rep, ch$off, ch$chain), ]
save_tab(ch, "D4_cadeias")
d4 <- do.call(rbind, lapply(split(ch, ch$fit), function(g) data.frame(fit = g$fit[1], grupo = g$grupo[1], rep = g$rep[1], off = g$off[1], converged_loc = g$converged_loc[1],
  n_div_total = sum(g$n_div), n_cad_com_div = sum(g$n_div > 0), share_div_pior_cadeia = if (sum(g$n_div)) max(g$n_div) / sum(g$n_div) else NA,
  stepsize_min = min(g$stepsize), stepsize_max = max(g$stepsize), razao_stepsize = max(g$stepsize) / min(g$stepsize),
  ebfmi_min = min(g$ebfmi), n_cad_ebfmi_lt_0.3 = sum(g$ebfmi < 0.3), max_frac_td_sat = max(g$frac_td_sat), max_treedepth = max(g$max_treedepth),
  max_abs_dev_cadeia = max(abs(c(g$dev_mu_logdelta, g$dev_tau_logdelta, g$dev_mu_alpha))))))
rownames(d4) <- NULL; save_tab(d4, "D4_por_ajuste")
d4s <- do.call(rbind, lapply(split(d4, paste(d4$grupo, ifelse(d4$converged_loc, "passa", "falha"))), function(g) data.frame(grupo_veredito = paste(g$grupo[1], ifelse(g$converged_loc[1], "passa", "falha")), n = nrow(g),
  `com div` = sum(g$n_div_total > 0), `mediana n_div` = median(g$n_div_total), `mediana share div na pior cadeia` = median(g$share_div_pior_cadeia, na.rm = TRUE),
  `ajustes c/ div concentradas (≥80% em 1 cadeia)` = sum(g$share_div_pior_cadeia >= 0.8, na.rm = TRUE), `mediana razão stepsize` = median(g$razao_stepsize), `min E-BFMI` = min(g$ebfmi_min), `ajustes c/ E-BFMI<0.3` = sum(g$n_cad_ebfmi_lt_0.3 > 0),
  `máx frac treedepth saturado` = max(g$max_frac_td_sat), `mediana |desvio de cadeia| máx (em SD)` = median(g$max_abs_dev_cadeia), check.names = FALSE)))
rownames(d4s) <- NULL; save_tab(d4s, "D4_resumo"); md <- c(md, mdtab(d4s)); emit("")
emit("Tabela por cadeia completa em `diagnostico/out/D4_cadeias.csv`; por ajuste em `D4_por_ajuste.csv`.")
emit("")

# ---- D5 -------------------------------------------------------------------------------------------------------------
emit("## D5 — FALHAS vs CONTROLES (descritivo)")
base$grupo <- ifelse(base$converged_loc, "converge_loc (175)", "falha_loc (25)")
tt <- table(base$scheme, factor(base$converged_loc, levels = c(TRUE, FALSE))); sc <- as.data.frame.matrix(tt); sc$scheme <- rownames(sc); names(sc)[1:2] <- c("passa", "falha"); sc$prop_falha <- sc$falha / (sc$passa + sc$falha)
sc <- sc[, c("scheme", "passa", "falha", "prop_falha")]; save_tab(sc, "D5_falha_por_esquema_200")
emit("Piloto, as 200 réplicas do braço 2 (CSV): falha de localização por esquema."); emit(""); md <- c(md, mdtab(sc)); emit("")
base$occ_tercil <- NA
for (s in unique(base$scheme)) { i <- base$scheme == s; q <- quantile(base$n_occ[i], c(1/3, 2/3)); base$occ_tercil[i] <- as.character(cut(base$n_occ[i], c(-Inf, q, Inf), labels = c("baixo", "médio", "alto"))) }
oc <- do.call(rbind, lapply(split(base, base$occ_tercil), function(g) data.frame(`n_occ (tercil dentro do esquema)` = g$occ_tercil[1], n = nrow(g), falhas = sum(!g$converged_loc), prop_falha = mean(!g$converged_loc), check.names = FALSE)))
save_tab(oc, "D5_falha_por_nocc_tercil"); md <- c(md, mdtab(oc)); emit("")
q5 <- function(x) sprintf("%.1f [%.1f; %.1f]", median(x), min(x), max(x))
g5 <- data.frame(grupo = c("FALHAS (25, CSV)", "Controles (10, CSV)", "Demais convergidas (175, CSV)"),
  n_signals_med_min_max = c(q5(base$n_signals[!base$converged_loc]), q5(base$n_signals[base$rep %in% sel$rep[sel$grupo == "CONTROLE"]]), q5(base$n_signals[base$converged_loc])),
  n_occ_med_min_max = c(q5(base$n_occ[!base$converged_loc]), q5(base$n_occ[base$rep %in% sel$rep[sel$grupo == "CONTROLE"]]), q5(base$n_occ[base$converged_loc])))
save_tab(g5, "D5_nsignals_nocc"); emit("n_signals e n_occ (mediana [mín; máx]); diferenças de n_signals refletem o esquema (twolag tem T=70):"); emit(""); md <- c(md, mdtab(g5)); emit("")
pe <- do.call(rbind, lapply(c("FALHA", "CONTROLE"), function(g) { x <- F[F$grupo == g & F$off == 0, ]
  data.frame(grupo = g, n = nrow(x), t(sapply(POP_PARS_D, function(v) sprintf("%.2f [%.2f; %.2f]", median(x[[paste0("mean_", v)]]), min(x[[paste0("mean_", v)]]), max(x[[paste0("mean_", v)]])))), check.names = FALSE) }))
tr <- c(mu_beta = -0.5, mu_alpha = 1.0, mu_logdelta = log(0.5), tau_beta = 0.2, tau_alpha = 0.25, tau_logdelta = 0.5, rho = 0)
pe <- rbind(pe, data.frame(grupo = "verdade", n = NA, t(sprintf("%.2f", tr)), check.names = FALSE) |> setNames(names(pe)))
save_tab(pe, "D5_estimativas_pontuais")
emit("Médias posteriores dos refits (semente original), mediana [mín; máx] entre bases:"); emit(""); md <- c(md, mdtab(pe)); emit("")
emit("Cadeias do refit (semente original): ")
emit("")
tm <- do.call(rbind, lapply(split(F, paste(F$grupo, F$off)), function(g) data.frame(grupo_semente = paste(g$grupo[1], "+", g$off[1]), n = nrow(g), runtime_mediana_s = median(g$runtime_s), runtime_min_s = min(g$runtime_s), runtime_max_s = max(g$runtime_s))))
save_tab(tm, "tempos"); md <- c(md, mdtab(tm)); emit("")

# ---- D6 -------------------------------------------------------------------------------------------------------------
emit("## D6 — alpha_spearman e alpha_shrinkage (CSV, braço 2, M3, 200 réplicas; sem refit)")
sp <- m3[m3$estimand == "alpha_spearman", c("rep", "scheme", "estimate")]; names(sp)[3] <- "spearman"
sh <- m3[m3$estimand == "alpha_shrinkage", c("rep", "estimate")]; names(sh)[2] <- "shrink"
x6 <- merge(sp, sh, by = "rep"); x6 <- merge(x6, base[, c("rep", "converged_loc")], by = "rep"); stopifnot(nrow(x6) == 200)
qq <- function(v) quantile(v, c(0, .1, .25, .5, .75, .9, 1), names = FALSE)
d6 <- do.call(rbind, lapply(c("fixed", "jitter", "twolag", "todos"), function(s) { g <- if (s == "todos") x6 else x6[x6$scheme == s, ]
  rbind(data.frame(esquema = s, metrica = "alpha_spearman", n = nrow(g), t(setNames(qq(g$spearman), c("min", "q10", "q25", "mediana", "q75", "q90", "max")))),
        data.frame(esquema = s, metrica = "alpha_shrinkage", n = nrow(g), t(setNames(qq(g$shrink), c("min", "q10", "q25", "mediana", "q75", "q90", "max"))))) }))
save_tab(d6, "D6_distribuicao"); md <- c(md, mdtab(d6)); emit("")
cr <- data.frame(escopo = c("todas (200)", "fixed", "jitter", "twolag"), cor_spearman_entre_metricas = c(cor(x6$spearman, x6$shrink, method = "spearman"), sapply(c("fixed", "jitter", "twolag"), function(s) cor(x6$spearman[x6$scheme == s], x6$shrink[x6$scheme == s], method = "spearman"))),
  cor_pearson = c(cor(x6$spearman, x6$shrink), sapply(c("fixed", "jitter", "twolag"), function(s) cor(x6$spearman[x6$scheme == s], x6$shrink[x6$scheme == s]))))
save_tab(cr, "D6_correlacao"); md <- c(md, mdtab(cr)); emit("")
hi <- x6$shrink > 0.3
d6b <- data.frame(`réplicas com alpha_shrinkage > 0.3` = sum(hi), `... ≤ 0.3` = sum(!hi), `Spearman mediano (shrinkage > 0.3)` = if (any(hi)) median(x6$spearman[hi]) else NA,
                  `Spearman mediano (shrinkage ≤ 0.3)` = if (any(!hi)) median(x6$spearman[!hi]) else NA,
                  `réplicas com Spearman < 0.70` = sum(x6$spearman < 0.7), check.names = FALSE)
save_tab(d6b, "D6_shrink_gt_0.3"); md <- c(md, mdtab(d6b)); emit("")
d6c <- do.call(rbind, lapply(c("fixed", "jitter", "twolag"), function(s) { g <- x6[x6$scheme == s, ]; data.frame(esquema = s, n = nrow(g), n_shrink_gt_0.3 = sum(g$shrink > 0.3), spearman_mediano_nesse_grupo = if (any(g$shrink > 0.3)) median(g$spearman[g$shrink > 0.3]) else NA) }))
save_tab(d6c, "D6_shrink_gt_0.3_por_esquema"); md <- c(md, mdtab(d6c)); emit("")
emit("alpha_shrinkage = SD(médias posteriores de alpha_i) / SD(alpha_i verdadeiro), como calculado em `fit_one`: valores maiores = MENOS encolhimento. O corte 0.3 foi aplicado literalmente a esse valor.")
emit("")
writeLines(md, "diagnostico/tabelas.md")
cat("tabelas.md escrito\n")
