## D1 — Reprodutibilidade da falha (FALHAS: 2 refits por base)
Por base (falha = regra de localização violada no refit):

| rep | scheme | refit_orig | refit_mais1000 | n_refits | n_falha | classes |
|---|---|---|---|---|---|---|
| 10 | jitter | falha |  | 1 | 1 | só divergências |

Resumo: 

| falhas em ambos os refits | falha em exatamente 1 | passa em ambos | bases com 2 refits |
|---|---|---|---|
| 0 | 0 | 0 | 0 |

| grupo | n | n_falha_loc | prop_falha |
|---|---|---|---|
| FALHAS (refit semente original) | 1 | 1 | 1 |
| FALHAS (refit semente+1000) | 0 | 0 |  |
| CONTROLES (refit semente original) | 0 | 0 |  |

Nota: no piloto, as 25 FALHAS tinham converged_loc = FALSE por construção; os CONTROLES, TRUE. A taxa de falha dos CONTROLES no refit mede o quanto o veredito muda por sorte da cadeia quando a base originalmente passou.

## D2 — Causa por refit (condição violada e parâmetro de localização)
Contagem por classe:

| grupo | só divergências |
|---|---|
| FALHA | 1 |

| grupo | n | div>0.5% | R-hat>1.01 (qualquer loc) | ESS (qualquer loc) | ESS bulk<400 | ESS tail<400 |
|---|---|---|---|---|---|---|
| FALHA | 1 | 1 | 0 | 0 | 0 | 0 |

Violações por parâmetro de localização:

| grupo | param | n_rhat | n_essb | n_esst | min_essb | min_esst | max_rhat |
|---|---|---|---|---|---|---|---|
| FALHA | mu_beta | 0 | 0 | 0 | 3825.807 | 5111.668 | 1.001 |
| FALHA | mu_alpha | 0 | 0 | 0 | 799.805 | 1741.221 | 1.005 |
| FALHA | mu_logdelta | 0 | 0 | 0 | 1659.305 | 2807.491 | 1.002 |

## D3 — Geometria das divergências
Diferença padronizada dz = (média das draws divergentes − média das não divergentes) / SD das não divergentes, por ajuste com divergências (n = 1); ld_min/ld_max = mínimo/máximo de log delta_p entre as 10 primeiras pessoas, por draw.

| var | n_fits_com_div | mediana_dz | q25_dz | q75_dz | n_fits_dz_neg | n_fits_dz_pos |
|---|---|---|---|---|---|---|
| tau_logdelta | 1 | 2.059 | 2.059 | 2.059 | 0 | 1 |
| rho | 1 | 1.337 | 1.337 | 1.337 | 0 | 1 |
| tau_alpha | 1 | 1.922 | 1.922 | 1.922 | 0 | 1 |
| tau_beta | 1 | -1.465 | -1.465 | -1.465 | 1 | 0 |
| mu_logdelta | 1 | -0.427 | -0.427 | -0.427 | 1 | 0 |
| ld_min | 1 | -0.798 | -0.798 | -0.798 | 1 | 0 |
| ld_max | 1 | -0.220 | -0.220 | -0.220 | 1 | 0 |

Sinal de funil (entre 1 ajustes com divergências):

| medida | mediana | min | max |
|---|---|---|---|
| fração das div. com tau_logdelta ≤ q10 do ajuste (esperado sob nulo: 0.10) | 0.000 | 0.000 | 0.000 |
| fração das div. com tau_logdelta ≤ q25 (nulo: 0.25) | 0.015 | 0.015 | 0.015 |
| cor(div, log tau_logdelta) | 0.164 | 0.164 | 0.164 |
| cor(div, rho) | 0.121 | 0.121 | 0.121 |
| cor(div, tau_alpha) | 0.173 | 0.173 | 0.173 |
| cor(div, ld_max) | -0.020 | -0.020 | -0.020 |
| cor(div, ld_min) | -0.072 | -0.072 | -0.072 |

Correlações posteriores entre pares (mediana entre ajustes; 21 pares, ordenados por |mediana FALHA|, top 8):

| par | mediana_FALHA | mediana_CONTROLE | max_abs_FALHA |
|---|---|---|---|
| mu_alpha ~ mu_logdelta | 0.663 |  | 0.663 |
| tau_logdelta ~ rho | 0.589 |  | 0.589 |
| tau_alpha ~ rho | 0.462 |  | 0.462 |
| mu_beta ~ mu_logdelta | 0.457 |  | 0.457 |
| mu_alpha ~ tau_logdelta | 0.368 |  | 0.368 |
| tau_alpha ~ tau_logdelta | 0.313 |  | 0.313 |
| mu_alpha ~ rho | 0.310 |  | 0.310 |
| mu_beta ~ tau_beta | 0.295 |  | 0.295 |

Gráficos de pares (vermelho = draw divergente): `pairs_FALHA_rep010_s0.png` em `diagnostico/out/`.

## D4 — Cadeias (step size, E-BFMI, divergências, treedepth por cadeia)
| grupo_veredito | n | com div | mediana n_div | mediana share div na pior cadeia | ajustes c/ div concentradas (≥80% em 1 cadeia) | mediana razão stepsize | min E-BFMI | ajustes c/ E-BFMI<0.3 | máx frac treedepth saturado | mediana |desvio de cadeia| máx (em SD) |
|---|---|---|---|---|---|---|---|---|---|---|
| FALHA falha | 1 | 1 | 67 | 0.672 | 0 | 2.788 | 0.733 | 0 | 0 | 0.129 |

Tabela por cadeia completa em `diagnostico/out/D4_cadeias.csv`; por ajuste em `D4_por_ajuste.csv`.

## D5 — FALHAS vs CONTROLES (descritivo)
Piloto, as 200 réplicas do braço 2 (CSV): falha de localização por esquema.

| scheme | passa | falha | prop_falha |
|---|---|---|---|
| fixed | 54 | 12 | 0.182 |
| jitter | 58 | 9 | 0.134 |
| twolag | 63 | 4 | 0.060 |

| n_occ (tercil dentro do esquema) | n | falhas | prop_falha |
|---|---|---|---|
| alto | 66 | 6 | 0.091 |
| baixo | 68 | 11 | 0.162 |
| médio | 66 | 8 | 0.121 |

n_signals e n_occ (mediana [mín; máx]); diferenças de n_signals refletem o esquema (twolag tem T=70):

| grupo | n_signals_med_min_max | n_occ_med_min_max |
|---|---|---|
| FALHAS (25, CSV) | 100.0 [100.0; 116.5] | 54.6 [50.5; 81.9] |
| Controles (10, CSV) | 100.0 [100.0; 116.7] | 56.8 [52.3; 82.4] |
| Demais convergidas (175, CSV) | 100.0 [100.0; 119.8] | 55.6 [50.4; 90.0] |

Médias posteriores dos refits (semente original), mediana [mín; máx] entre bases:

| grupo | n | mu_beta | mu_alpha | mu_logdelta | tau_beta | tau_alpha | tau_logdelta | rho |
|---|---|---|---|---|---|---|---|---|
| FALHA | 1 | -0.49 [-0.49; -0.49] | 1.24 [1.24; 1.24] | -0.58 [-0.58; -0.58] | 0.17 [0.17; 0.17] | 0.28 [0.28; 0.28] | 0.57 [0.57; 0.57] | 0.17 [0.17; 0.17] |
| CONTROLE | 0 | NA [Inf; -Inf] | NA [Inf; -Inf] | NA [Inf; -Inf] | NA [Inf; -Inf] | NA [Inf; -Inf] | NA [Inf; -Inf] | NA [Inf; -Inf] |
| verdade |  | -0.50 | 1.00 | -0.69 | 0.20 | 0.25 | 0.50 | 0.00 |

Cadeias do refit (semente original): 

| grupo_semente | n | runtime_mediana_s | runtime_min_s | runtime_max_s |
|---|---|---|---|---|
| FALHA + 0 | 1 | 614.329 | 614.329 | 614.329 |

## D6 — alpha_spearman e alpha_shrinkage (CSV, braço 2, M3, 200 réplicas; sem refit)
| esquema | metrica | n | min | q10 | q25 | mediana | q75 | q90 | max |
|---|---|---|---|---|---|---|---|---|---|
| fixed | alpha_spearman | 66 | -0.282 | 0.180 | 0.274 | 0.346 | 0.403 | 0.443 | 0.512 |
| fixed | alpha_shrinkage | 66 | 0.090 | 0.132 | 0.222 | 0.313 | 0.512 | 0.713 | 1.348 |
| jitter | alpha_spearman | 67 | -0.094 | 0.205 | 0.294 | 0.351 | 0.394 | 0.474 | 0.511 |
| jitter | alpha_shrinkage | 67 | 0.081 | 0.137 | 0.191 | 0.285 | 0.488 | 0.703 | 1.110 |
| twolag | alpha_spearman | 67 | -0.096 | 0.226 | 0.328 | 0.410 | 0.495 | 0.539 | 0.663 |
| twolag | alpha_shrinkage | 67 | 0.058 | 0.138 | 0.214 | 0.336 | 0.549 | 0.807 | 1.480 |
| todos | alpha_spearman | 200 | -0.282 | 0.190 | 0.294 | 0.372 | 0.434 | 0.500 | 0.663 |
| todos | alpha_shrinkage | 200 | 0.058 | 0.133 | 0.205 | 0.314 | 0.539 | 0.724 | 1.480 |

| escopo | cor_spearman_entre_metricas | cor_pearson |
|---|---|---|
| todas (200) | 0.348 | 0.318 |
| fixed | 0.299 | 0.244 |
| jitter | 0.226 | 0.275 |
| twolag | 0.464 | 0.404 |

| réplicas com alpha_shrinkage > 0.3 | ... ≤ 0.3 | Spearman mediano (shrinkage > 0.3) | Spearman mediano (shrinkage ≤ 0.3) | réplicas com Spearman < 0.70 |
|---|---|---|---|---|
| 105 | 95 | 0.389 | 0.346 | 200 |

| esquema | n | n_shrink_gt_0.3 | spearman_mediano_nesse_grupo |
|---|---|---|---|
| fixed | 66 | 34 | 0.356 |
| jitter | 67 | 33 | 0.353 |
| twolag | 67 | 38 | 0.451 |

alpha_shrinkage = SD(médias posteriores de alpha_i) / SD(alpha_i verdadeiro), como calculado em `fit_one`: valores maiores = MENOS encolhimento. O corte 0.3 foi aplicado literalmente a esse valor.

