# EXPLORATÓRIO — Diagnóstico do piloto 1 do P2 (por que o M3 do braço 2 falhou a regra de localização)

> **TUDO NESTE DOCUMENTO É EXPLORATÓRIO.** O resultado registrado do piloto 1 (NO-GO) não é alterado nem reanalisado. Nenhuma correção foi testada. Base: commit congelado `2f76acb0a9e18d145c18a243d60ceab89bab1ef9`, branch `diagnostico-piloto1`; código novo só em `diagnostico/`.

## Método (curto)
- 25 FALHAS (braço 2, M3, `converged_loc` FALSE no CSV: fixed 12, jitter 9, twolag 4) e 10 CONTROLES (reps ímpares crescentes com `converged_loc` TRUE; fixed 4, jitter 3, twolag 3 — 10 não divide por 3, o extra foi para `fixed`). Ids, esquema, n_signals e n_occ em `selecao.csv`.
- Refits do M3 (`m3_hier_r1_rs`) via `sim_arm`/`fit_model` de `R/pilot.R`, sem `run_pilot.R`: warmup 1000, sampling 2000, adapt_delta 0.95, 4 cadeias, 1 thread/cadeia. FALHAS: semente original e original+1000; CONTROLES: semente original. Total 60 ajustes, 0 erros.
- Regra `converged_loc` reimplementada em `lib.R` de forma idêntica à de `fit_one` (R-hat ≤ 1.01; ESS bulk e tail ≥ 400 em mu_beta, mu_alpha, mu_logdelta; frac. divergências ≤ 0.005); `analise.R` verifica que veredito = nenhuma condição violada.
- **Teste de fumaça (F):** o refit com a semente original reproduz o CSV *bit a bit* (rep 10: R-hat máx 1.018204, 67 divergências, mesmas médias/SD posteriores). Isso valeu para as 25 FALHAS e 10 CONTROLES (mesmo veredito, mesmo n_div, diferença de R-hat = 0). Consequência: os refits com semente original **não** são réplicas independentes; **o único teste independente de "sorte da cadeia" é o refit com semente+1000** (25 ajustes). Os 25/25 e 0/10 abaixo são tautológicos.

## O que os dados mostram
1. **D1.** Com semente+1000, 13 das 25 bases falham de novo (52%) e 12 passam; nenhuma base "passa em ambos" porque o refit original é o próprio piloto. Há, portanto, um componente específico da base (13 falham duas vezes) e um componente de sorte da cadeia (12 passam com outra semente). Não há controle com semente nova (ver "não investigado"), então não dá para dizer quanto da taxa de 52% é maior que a de uma base qualquer.
2. **D2.** Os 50 refits de FALHAS: 12 passam (todos com semente+1000), 38 falham — misto 16, só R-hat 11, só divergências 8, só ESS 3. As violações recaem **só em mu_alpha (R-hat 26, ESS bulk 17, tail 4) e mu_logdelta (R-hat 14, ESS bulk 9, tail 2); mu_beta nunca viola**. Divergências > 0.5% em 16/50. Nos CONTROLES (10), nenhuma condição violada, mas o ESS bulk mínimo de mu_alpha/mu_logdelta é 417/416, colado no corte 400 (FALHAS: mínimo 126/140).
3. **D3.** Há divergências em 43/50 refits de FALHAS e em 7/10 controles (as estatísticas abaixo agregam esses 50 ajustes com divergências). Draws divergentes têm tau_logdelta (dz mediano +1.8 SD), rho (+1.4) e tau_alpha (+1.8) **mais altos**, não mais baixos, que as não divergentes; log delta_p mínimo entre as 10 pessoas é mais baixo (dz −0.9) e o máximo mais alto (+0.7). Não há sinal do funil clássico (tau baixo): mediana 0% das divergências caem no decil inferior de tau_logdelta (nulo 10%). Correlações posteriores medianas (FALHAS): mu_alpha~mu_logdelta 0.76 (controles 0.73), tau_logdelta~rho 0.56, mu_alpha~tau_logdelta 0.48, mu_logdelta~tau_logdelta 0.45. A crista mu_alpha–mu_logdelta existe também nos controles.
4. **D4.** Nenhum ajuste teve E-BFMI < 0.3 (mínimo 0.67) nem saturação de treedepth (0%). Razão de step size entre cadeias: mediana ≈ 1.4–1.5 (cadeias adaptam step sizes diferentes). Nos ajustes de FALHAS que falham, a mediana de 74.5% das divergências está na pior cadeia e em 11/38 ≥ 80% ficam numa só cadeia; no refit de controles, 4/10 (mas com mediana de 1 divergência). Ou seja, em parte dos ajustes uma cadeia concentra as divergências, em outros elas se distribuem.
5. **D5.** Taxa de falha de localização nas 200 réplicas por esquema: fixed 12/66 (18%), jitter 9/67 (13%), twolag 4/67 (6%). Por tercil de n_occ dentro do esquema: baixo 11/68, médio 8/66, alto 6/66. n_signals e n_occ de FALHAS e controles se sobrepõem (tabela). Médias posteriores de FALHAS e CONTROLES estão em torno da verdade; rho nas FALHAS tem mediana 0.18 [−0.22; 0.46] (verdade 0), nos controles −0.05; tau_alpha 0.24 vs 0.17 (verdade 0.25). Descrição apenas, sem teste.
6. **D6.** O Spearman de alpha é baixo em todas as réplicas, não só nas FALHAS: mediana 0.37 (twolag 0.41, jitter 0.35, fixed 0.35); 200/200 abaixo de 0.70, máximo 0.66. alpha_shrinkage (= SD das médias posteriores / SD verdadeiro; maior = *menos* encolhimento) tem mediana 0.31; 105 réplicas > 0.3, com Spearman mediano 0.39 (vs 0.35 nas ≤ 0.3). Correlação de Spearman entre as duas métricas: 0.35.
7. **Tempos medidos:** mediana 383 s (controles), 411 s (FALHAS, semente original), 387 s (FALHAS +1000); máximo 1280 s; soma de ajustes 7.3 h (o CSV do piloto registra 450–740 s em máquina diferente).

## Tabelas completas (D1–D6)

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


## O que NÃO foi investigado
- Taxa de falha de localização com sementes novas em bases que **passaram** no piloto (os controles só foram ajustados com a semente original, que é determinística): falta o contrafactual para os 52% de reincidência.
- Qualquer correção (outra prior, parametrização, mais iterações, adapt_delta maior, fixar rho): proibido pelas regras e não testado.
- Braço 1, e os métodos C1–C3; M3 com dados de outro gerador ou com N, T diferentes.
- Parâmetros individuais além de 10 pessoas (apenas log delta_p das 10 primeiras foram salvos); alpha_p e beta_p ficaram só no resumo posterior (R-hat/ESS), em `fits/*.rds`.
- Sensibilidade à inicialização (`init = 0.5`) e comparação com o M3 não-rs (`m3_hier_r1.stan`).
- Por que o R-hat/ESS de mu_alpha e mu_logdelta degradam: apenas descrito; nenhuma análise causal (por ex. perfil da verossimilhança ou posterior sob a prior sozinha).
- A origem do alpha_spearman baixo (D6) não foi investigada; não há refit nem verdade-versus-estimativa por pessoa além do que está nos CSVs.

## Hipóteses para a decisão do Marcus (não são recomendações de correção)
- **H1 — Crista (mu_alpha, mu_logdelta) como gargalo de amostragem.** Evidência: as violações são só nesses dois parâmetros (mu_beta nunca); correlação posterior mediana 0.76 entre eles (0.73 nos controles); ESS bulk mínimo nos controles já está em ~416, quase no corte, e nas FALHAS cai a 126–140. A diferença entre FALHA e controle pareceria de grau, não de natureza.
- **H2 — Parte da falha é sorte da cadeia, parte é específica da base.** Evidência: com semente+1000, 12/25 passam e 13/25 falham de novo (D1); os refits +1000 que falham têm classes variadas (misto 7, só R-hat 2, só ESS 2, só divergências 2).
- **H3 — As divergências estão ligadas a valores altos de tau_logdelta, tau_alpha e rho (e a log delta_p extremos), não ao funil de tau baixo.** Evidência: dz mediano +1.8/+1.8/+1.4 e ld_min dz −0.9 (D3); 0% das divergências no decil inferior de tau_logdelta. Isso aponta para a região de rho e de tau altos (a correlação posterior tau_logdelta~rho 0.56), ainda sem teste causal.
- **H4 — A falha de regra de localização não vem de cadeia travada com E-BFMI baixo ou treedepth saturado.** Evidência: E-BFMI mínimo 0.67, saturação de treedepth 0% em todos os 60 ajustes; porém as divergências se concentram numa cadeia em 11/38 ajustes que falham, e os step sizes diferem ~1.5× entre cadeias, compatível com adaptação heterogênea entre cadeias.
- **H5 — A regra de localização é sensível a poucas unidades de ESS em mu_alpha/mu_logdelta e a recuperação de alpha é fraca de qualquer forma.** Evidência: controles com ESS bulk 416–417 no mínimo; Spearman de alpha mediano 0.37 em todas as 200 réplicas (D6), independente de a réplica ter falhado. A passagem/falha da regra pode estar capturando só uma parte do problema de identificação de alpha.
- **H6 — Esquema como fator descritivo.** Evidência: falha em 18% (fixed), 13% (jitter), 6% (twolag) nas 200 réplicas; sem teste de significância e com 25 eventos no total.

## Reprodutibilidade, versões, instalações e incidentes
- R 4.6.2; CmdStan 2.40.0; cmdstanr 0.9.0; posterior 1.8.1; g++ 13.3.0; kernel Linux 6.18.44; nproc 4. Base: `2f76acb0a9e18d145c18a243d60ceab89bab1ef9`. Commit final: ver o histórico da branch `diagnostico-piloto1` (o hash final é informado na resposta).
- **Instalado via `setup_cloud.sh` (listado antes de rodar):** R 4.6.2 (apt: repositório CRAN-Ubuntu + arquivo Ubuntu; r-base-core/r-base-dev, libuv1-dev, build-essential, gnupg, curl, ca-certificates); pacotes R do CRAN (posterior 1.8.1, data.table 1.18.6.1, testthat 3.3.2, jsonlite 2.0.0, processx 3.10.0, remotes, R6, checkmate, withr, ps e dependências); cmdstanr 0.9.0 (git clone do GitHub stan-dev/cmdstanr, tag v0.9.0); CmdStan 2.40.0 (release do GitHub), compilado com os modelos do projeto. Nada mais foi instalado.
- **Comandos negados:** nenhum pelo classificador de segurança. O harness bloqueou apenas chamadas `sleep N` encadeadas (substituídas por loops `until`).
- **Incidentes:** (i) a 1ª tentativa de refit falhou no pós-processamento (indexação de `draws_array`), perdendo 1 ajuste de 11 min; log em `refits_tentativa1_erro_posprocessamento.log`; o código foi corrigido e os refits recomeçaram do zero (nenhum resultado da tentativa 1 foi usado). (ii) O container reiniciou duas vezes durante a execução, matando o runner; ele foi relançado e, por ser idempotente, retomou do último ajuste salvo. Isso não afeta os resultados (cada ajuste é independente e salvo atomicamente).
- Arquivos: `lib.R`, `select.R`, `run_refits.R`, `analise.R`, `sync_loop.sh`, `selecao.csv`, `fits/*.rds` (draws e diagnósticos por ajuste), `out/*.csv` e `out/pairs_*.png`.
