## D1 — Reprodutibilidade da falha (FALHAS: 2 refits por base)
Por base (falha = regra de localização violada no refit):

| rep | scheme | refit_orig | refit_mais1000 | n_refits | n_falha | classes |
|---|---|---|---|---|---|---|
| 10 | jitter | falha | falha | 2 | 2 | só divergências / só divergências |
| 13 | jitter | falha | passa | 2 | 1 | só divergências / passa |
| 33 | fixed | falha | passa | 2 | 1 | misto / passa |
| 51 | fixed | falha | falha | 2 | 2 | misto / só ESS |
| 57 | fixed | falha | falha | 2 | 2 | só R-hat / misto |
| 61 | jitter | falha | passa | 2 | 1 | só R-hat / passa |
| 63 | fixed | falha | passa | 2 | 1 | só R-hat / passa |
| 77 | twolag | falha | falha | 2 | 2 | só divergências / misto |
| 85 | jitter | falha | falha | 2 | 2 | só R-hat / só R-hat |
| 90 | fixed | falha | passa | 2 | 1 | só R-hat / passa |
| 93 | fixed | falha | passa | 2 | 1 | só divergências / passa |
| 111 | fixed | falha | falha | 2 | 2 | só ESS / misto |
| 120 | fixed | falha | passa | 2 | 1 | misto / passa |
| 136 | jitter | falha | falha | 2 | 2 | só R-hat / só R-hat |
| 142 | jitter | falha | passa | 2 | 1 | misto / passa |
| 143 | twolag | falha | passa | 2 | 1 | misto / passa |
| 145 | jitter | falha | falha | 2 | 2 | só R-hat / misto |
| 153 | fixed | falha | falha | 2 | 2 | misto / misto |
| 162 | fixed | falha | falha | 2 | 2 | misto / misto |
| 172 | jitter | falha | passa | 2 | 1 | só divergências / passa |
| 173 | twolag | falha | falha | 2 | 2 | só R-hat / só divergências |
| 186 | fixed | falha | falha | 2 | 2 | misto / misto |
| 187 | jitter | falha | passa | 2 | 1 | misto / passa |
| 194 | twolag | falha | passa | 2 | 1 | só divergências / passa |
| 198 | fixed | falha | falha | 2 | 2 | só R-hat / só ESS |

Resumo: 

| falhas em ambos os refits | falha em exatamente 1 | passa em ambos | bases com 2 refits |
|---|---|---|---|
| 13 | 12 | 0 | 25 |

| grupo | n | n_falha_loc | prop_falha |
|---|---|---|---|
| FALHAS (refit semente original) | 25 | 25 | 1.00 |
| FALHAS (refit semente+1000) | 25 | 13 | 0.52 |
| CONTROLES (refit semente original) | 10 | 0 | 0.00 |

Nota: o refit com a semente original reproduz o CSV do piloto bit a bit (verificado nas 25 FALHAS e 10 CONTROLES: mesmo veredito, mesmo n_div, mesmo R-hat máx), logo 25/25 e 0/10 NÃO são evidência independente; o teste independente é o refit com semente+1000.

## D2 — Causa por refit (condição violada e parâmetro de localização)
Contagem por classe:

| grupo | misto | passa | só ESS | só R-hat | só divergências |
|---|---|---|---|---|---|
| CONTROLE | 0 | 10 | 0 | 0 | 0 |
| FALHA | 16 | 12 | 3 | 11 | 8 |

| grupo | n | div>0.5% | R-hat>1.01 (qualquer loc) | ESS (qualquer loc) | ESS bulk<400 | ESS tail<400 |
|---|---|---|---|---|---|---|
| CONTROLE | 10 | 0 | 0 | 0 | 0 | 0 |
| FALHA | 50 | 16 | 26 | 18 | 17 | 4 |

Violações por parâmetro de localização:

| grupo | param | n_rhat | n_essb | n_esst | min_essb | min_esst | max_rhat |
|---|---|---|---|---|---|---|---|
| CONTROLE | mu_beta | 0 | 0 | 0 | 2733.426 | 4874.541 | 1.002 |
| CONTROLE | mu_alpha | 0 | 0 | 0 | 417.052 | 1112.340 | 1.007 |
| CONTROLE | mu_logdelta | 0 | 0 | 0 | 415.640 | 1084.048 | 1.007 |
| FALHA | mu_beta | 0 | 0 | 0 | 1896.289 | 791.352 | 1.005 |
| FALHA | mu_alpha | 26 | 17 | 4 | 126.118 | 59.363 | 1.029 |
| FALHA | mu_logdelta | 14 | 9 | 2 | 139.613 | 68.047 | 1.026 |

## D3 — Geometria das divergências
Diferença padronizada dz = (média das draws divergentes − média das não divergentes) / SD das não divergentes, por ajuste com divergências (n = 50); ld_min/ld_max = mínimo/máximo de log delta_p entre as 10 primeiras pessoas, por draw.

| var | n_fits_com_div | mediana_dz | q25_dz | q75_dz | n_fits_dz_neg | n_fits_dz_pos |
|---|---|---|---|---|---|---|
| tau_logdelta | 50 | 1.805 | 1.432 | 2.165 | 1 | 49 |
| rho | 50 | 1.413 | 1.250 | 1.543 | 0 | 50 |
| tau_alpha | 50 | 1.768 | 1.511 | 2.025 | 1 | 49 |
| tau_beta | 50 | -0.255 | -0.664 | 0.018 | 36 | 14 |
| mu_logdelta | 50 | 0.007 | -0.395 | 0.594 | 23 | 27 |
| ld_min | 50 | -0.945 | -1.394 | -0.515 | 46 | 4 |
| ld_max | 50 | 0.740 | 0.302 | 1.100 | 7 | 43 |

Sinal de funil (entre 50 ajustes com divergências):

| medida | mediana | min | max |
|---|---|---|---|
| fração das div. com tau_logdelta ≤ q10 do ajuste (esperado sob nulo: 0.10) | 0.000 | 0.000 | 0.007 |
| fração das div. com tau_logdelta ≤ q25 (nulo: 0.25) | 0.000 | 0.000 | 0.125 |
| cor(div, log tau_logdelta) | 0.081 | -0.002 | 0.349 |
| cor(div, rho) | 0.063 | 0.008 | 0.228 |
| cor(div, tau_alpha) | 0.099 | -0.004 | 0.304 |
| cor(div, ld_max) | 0.030 | -0.109 | 0.287 |
| cor(div, ld_min) | -0.044 | -0.578 | 0.010 |

Correlações posteriores entre pares (mediana entre ajustes; 21 pares, ordenados por |mediana FALHA|, top 8):

| par | mediana_FALHA | mediana_CONTROLE | max_abs_FALHA |
|---|---|---|---|
| mu_alpha ~ mu_logdelta | 0.763 | 0.730 | 0.833 |
| tau_logdelta ~ rho | 0.556 | 0.506 | 0.672 |
| mu_alpha ~ tau_logdelta | 0.484 | 0.281 | 0.683 |
| mu_logdelta ~ tau_logdelta | 0.453 | 0.402 | 0.756 |
| mu_beta ~ mu_logdelta | 0.402 | 0.430 | 0.495 |
| tau_alpha ~ rho | 0.380 | 0.200 | 0.533 |
| mu_alpha ~ rho | 0.362 | 0.238 | 0.527 |
| mu_beta ~ tau_beta | 0.307 | 0.303 | 0.377 |

Gráficos de pares (vermelho = draw divergente): `pairs_FALHA_rep143_s0.png`, `pairs_FALHA_rep063_s0.png`, `pairs_FALHA_rep033_s0.png`, `pairs_CONTROLE_rep003_s0.png` em `diagnostico/out/`.

## D4 — Cadeias (step size, E-BFMI, divergências, treedepth por cadeia)
| grupo_veredito | n | com div | mediana n_div | mediana share div na pior cadeia | ajustes c/ div concentradas (≥80% em 1 cadeia) | mediana razão stepsize | min E-BFMI | ajustes c/ E-BFMI<0.3 | máx frac treedepth saturado | mediana |desvio de cadeia| máx (em SD) |
|---|---|---|---|---|---|---|---|---|---|---|
| CONTROLE passa | 10 | 7 | 1 | 1.000 | 4 | 1.403 | 0.701 | 0 | 0 | 0.103 |
| FALHA falha | 38 | 31 | 23 | 0.745 | 11 | 1.489 | 0.668 | 0 | 0 | 0.170 |
| FALHA passa | 12 | 12 | 12 | 0.509 | 2 | 1.471 | 0.680 | 0 | 0 | 0.165 |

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
| FALHA | 25 | -0.50 [-0.59; -0.35] | 1.07 [0.85; 1.24] | -0.65 [-0.88; -0.29] | 0.18 [0.07; 0.29] | 0.24 [0.16; 0.37] | 0.56 [0.45; 0.71] | 0.18 [-0.22; 0.46] |
| CONTROLE | 10 | -0.48 [-0.61; -0.41] | 1.04 [0.73; 1.10] | -0.64 [-0.86; -0.51] | 0.20 [0.12; 0.30] | 0.17 [0.13; 0.32] | 0.52 [0.44; 0.64] | -0.05 [-0.18; 0.12] |
| verdade |  | -0.50 | 1.00 | -0.69 | 0.20 | 0.25 | 0.50 | 0.00 |

Cadeias do refit (semente original): 

| grupo_semente | n | runtime_mediana_s | runtime_min_s | runtime_max_s |
|---|---|---|---|---|
| CONTROLE + 0 | 10 | 383.491 | 281.911 | 476.508 |
| FALHA + 0 | 25 | 410.732 | 259.389 | 902.838 |
| FALHA + 1000 | 25 | 387.133 | 256.331 | 1279.727 |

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

