# EXPLORATÓRIO. Seleciona FALHAS e CONTROLES a partir dos CSVs do piloto (braço 2, M3).
d <- do.call(rbind, lapply(list.files("results/pilot", pattern = "^arm2_rep.*csv$", full.names = TRUE), read.csv, stringsAsFactors = FALSE))
m3 <- d[d$method == "M3" & d$estimand == "mu_beta", ]            # uma linha por réplica
m3 <- m3[order(m3$rep), ]
stopifnot(nrow(m3) == 200)
fal <- m3[!m3$converged_loc, ]
ctl_pool <- m3[m3$converged_loc & m3$rep %% 2 == 1, ]            # reps ímpares crescentes
quota <- c(fixed = 4, jitter = 3, twolag = 3)                    # 10 não divide por 3: o extra vai para 'fixed' (1ª da lista)
ctl <- do.call(rbind, lapply(names(quota), function(s) head(ctl_pool[ctl_pool$scheme == s, ], quota[[s]])))
ctl <- ctl[order(ctl$rep), ]
cols <- c("rep", "seed", "scheme", "n_signals", "n_occ", "converged", "converged_loc", "max_rhat", "min_ess_bulk", "min_ess_tail", "n_div", "frac_div", "runtime_s")
fal$grupo <- "FALHA"; ctl$grupo <- "CONTROLE"
sel <- rbind(fal[, c("grupo", cols)], ctl[, c("grupo", cols)])
write.csv(sel, "diagnostico/selecao.csv", row.names = FALSE)
cat("FALHAS:", nrow(fal), " CONTROLES:", nrow(ctl), "\n")
print(table(fal$scheme)); print(table(ctl$scheme)); print(sel[, c("grupo", "rep", "scheme", "n_signals", "n_occ", "max_rhat", "n_div")], row.names = FALSE)
