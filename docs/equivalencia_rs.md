# Equivalência: `m3_hier_r1_rs.stan` é o mesmo modelo que `m3_hier_r1.stan`

Sessão de preparação do piloto P2, 2026-12-06. R 4.6.2, CmdStan 2.40.0, cmdstanr 0.9.0, 4 vCPU. Nada de `PILOT`, `MINI`, `CRIT`, geradores, priors ou critérios foi alterado. `stan/m3_hier_r1.stan` está intacto (continua sendo o modelo registrado e o usado em `run_tests.R`).

## O que é diferente (só forma computacional)

1. `reduce_sum` sobre fatias de pessoas inteiras (as linhas de uma pessoa são contíguas, então a recursão `H_m = (H_(m-1) + alpha*zprev_m) * exp(-delta*dt_m)` nunca cruza uma fatia). Dado extra: `grainsize` (10 no piloto).
2. Correção do `inf*0` (efficiency_report, seção 3): em primeiras linhas `dt = 0` e `keep = 0`; se uma proposta de warmup faz `delta_p` estourar para `inf`, `inf*0 = NaN`. No rs usa-se `dt_eff = 1` nessas linhas, o que dá `exp(-inf)*0 = 0`, o mesmo valor que a máscara já impunha. A verossimilhança não muda; só some o aviso `Logit transformed probability parameter is nan`. Esta correção está **só no rs**; o arquivo de referência não foi tocado.
3. Priors, parâmetros, transformed parameters e `generated quantities` são idênticos linha a linha (`diff` entre os dois arquivos mostra só o bloco acima).

Não foram trazidos: `chol`, `cld`, métrica densa, `adapt_delta` 0,99 / `max_treedepth` 12.

## Método

`tools/equivalence_rs.R` e `tools/equivalence_rs_seeds.R` (reprodutíveis: `Rscript tools/...`). Dados: painéis do tamanho do mini (N = 30, T = 40) gerados por `sim_arm(MINI, ...)` nos quatro esquemas (arm1 paired; arm2 jitter, twolag, fixed), com as sementes `rep_seed(MINI, ...)`. Ambos os modelos compilados com as mesmas flags (`-march=native`, `STAN_NO_RANGE_CHECKS`); o rs também com `STAN_THREADS`.

- **(1) lp__ em parâmetros fixos** com `method=log_prob` do CmdStan (mesmos dados, mesmos parâmetros restritos, `sig_figs = 18`), 6 pontos por dataset (4 deles tirados da região da prior, 2 com escala dobrada), com e sem Jacobiano, `prior_only` 0 e 1 (a diferença entre os dois isola a verossimilhança), rs com 1 e 3 threads. Tolerâncias: lp 1e-10 relativo, gradiente 1e-8 relativo.
- **(2) médias a posteriori, mesma semente**: 4 cadeias, 1000 + 2000, `adapt_delta` 0,95, `init` 0,5, duas sementes (s1, s2) por dataset. Medida: diferença das médias em unidades do MCSE combinado (`z`). Controle nulo: o próprio modelo de referência contra ele mesmo com outra semente (s1 vs s2).
- **(3) médias a posteriori entre sementes**: 6 sementes por modelo, mesmas sementes, em dois datasets; teste de Welch sobre as 6 médias por modelo. Não depende de nenhuma estimativa de MCSE.

## Resultado

### (1) log_prob at identical fixed parameters (96 evaluations: 4 datasets x 6 points x prior_only{0,1} x jacobian{0,1})

| quantity | max over all evaluations |
|---|---|
| relative error of lp__ (rs, 1 thread, vs reference) | 2.86e-15 |
| relative error of lp__ (rs, 3 threads, vs reference) | 3.08e-15 |
| relative error of the likelihood alone, lp(prior_only=0) - lp(prior_only=1), rs 1 and 3 threads | 3.19e-15 |
| max relative error of the gradient w.r.t. the unconstrained parameters (rs, 1 thread) | 5.55e-17 |
| max relative error of the gradient (rs, 3 threads) | 5.55e-17 |
| prior-only evaluations: |lp_rs - lp_ref| (must be exactly the same density) | 0.00e+00 |

Example (worst case of the likelihood): arm2 rep2 (twolag), point 6: ll_ref = -1998.851949871417, ll_rs = -1998.851949871412

**log_prob equivalence (tolerance: lp 1e-10 relative, gradient 1e-8 relative): PASS**

### (2) posterior means (4 chains, 1000 warmup + 2000 sampling, adapt_delta 0.95, init 0.5)

| set | data | parameter | mean (first) | mean (second) | posterior SD | MCSE first | MCSE second | (second - first) / combined MCSE |
|---|---|---|---|---|---|---|---|---|
| A rs-ref seed1 | arm1 rep1 (paired) | mu_beta | -0.5587 | -0.5578 | 0.0824 | 0.0010 | 0.0009 | +0.65 |
| A rs-ref seed1 | arm1 rep1 (paired) | mu_alpha | 1.5373 | 1.5631 | 0.7406 | 0.0152 | 0.0125 | +1.31 |
| A rs-ref seed1 | arm1 rep1 (paired) | mu_logdelta | -0.3439 | -0.3335 | 0.7136 | 0.0139 | 0.0113 | +0.58 |
| A rs-ref seed1 | arm1 rep1 (paired) | tau_beta | 0.2250 | 0.2193 | 0.1054 | 0.0025 | 0.0022 | -1.71 |
| A rs-ref seed1 | arm1 rep1 (paired) | tau_alpha | 0.4302 | 0.4233 | 0.3120 | 0.0046 | 0.0044 | -1.09 |
| A rs-ref seed1 | arm1 rep1 (paired) | tau_logdelta | 0.5803 | 0.5554 | 0.3965 | 0.0071 | 0.0066 | -2.56 |
| A rs-ref seed1 | arm1 rep1 (paired) | rho | -0.0066 | -0.0187 | 0.4430 | 0.0064 | 0.0058 | -1.41 |
| B rs-ref seed2 | arm1 rep1 (paired) | mu_beta | -0.5585 | -0.5578 | 0.0814 | 0.0009 | 0.0008 | +0.57 |
| B rs-ref seed2 | arm1 rep1 (paired) | mu_alpha | 1.5407 | 1.5570 | 0.7382 | 0.0119 | 0.0129 | +0.93 |
| B rs-ref seed2 | arm1 rep1 (paired) | mu_logdelta | -0.3539 | -0.3489 | 0.6885 | 0.0106 | 0.0111 | +0.32 |
| B rs-ref seed2 | arm1 rep1 (paired) | tau_beta | 0.2255 | 0.2220 | 0.1062 | 0.0025 | 0.0024 | -1.02 |
| B rs-ref seed2 | arm1 rep1 (paired) | tau_alpha | 0.4247 | 0.4354 | 0.3074 | 0.0045 | 0.0045 | +1.69 |
| B rs-ref seed2 | arm1 rep1 (paired) | tau_logdelta | 0.5673 | 0.5677 | 0.3964 | 0.0068 | 0.0070 | +0.04 |
| B rs-ref seed2 | arm1 rep1 (paired) | rho | -0.0121 | -0.0224 | 0.4370 | 0.0056 | 0.0059 | -1.27 |
| C ref-ref (null) | arm1 rep1 (paired) | mu_beta | -0.5587 | -0.5585 | 0.0824 | 0.0010 | 0.0009 | +0.15 |
| C ref-ref (null) | arm1 rep1 (paired) | mu_alpha | 1.5373 | 1.5407 | 0.7406 | 0.0152 | 0.0119 | +0.18 |
| C ref-ref (null) | arm1 rep1 (paired) | mu_logdelta | -0.3439 | -0.3539 | 0.7136 | 0.0139 | 0.0106 | -0.57 |
| C ref-ref (null) | arm1 rep1 (paired) | tau_beta | 0.2250 | 0.2255 | 0.1054 | 0.0025 | 0.0025 | +0.14 |
| C ref-ref (null) | arm1 rep1 (paired) | tau_alpha | 0.4302 | 0.4247 | 0.3120 | 0.0046 | 0.0045 | -0.87 |
| C ref-ref (null) | arm1 rep1 (paired) | tau_logdelta | 0.5803 | 0.5673 | 0.3965 | 0.0071 | 0.0068 | -1.31 |
| C ref-ref (null) | arm1 rep1 (paired) | rho | -0.0066 | -0.0121 | 0.4430 | 0.0064 | 0.0056 | -0.64 |
| A rs-ref seed1 | arm2 rep1 (jitter) | mu_beta | -0.5333 | -0.5353 | 0.1278 | 0.0020 | 0.0018 | -0.72 |
| A rs-ref seed1 | arm2 rep1 (jitter) | mu_alpha | 0.7519 | 0.7746 | 0.3342 | 0.0104 | 0.0090 | +1.65 |
| A rs-ref seed1 | arm2 rep1 (jitter) | mu_logdelta | -0.9390 | -0.9183 | 0.5173 | 0.0153 | 0.0135 | +1.01 |
| A rs-ref seed1 | arm2 rep1 (jitter) | tau_beta | 0.2040 | 0.2015 | 0.1264 | 0.0030 | 0.0027 | -0.60 |
| A rs-ref seed1 | arm2 rep1 (jitter) | tau_alpha | 0.3518 | 0.3442 | 0.2233 | 0.0056 | 0.0048 | -1.02 |
| A rs-ref seed1 | arm2 rep1 (jitter) | tau_logdelta | 0.6127 | 0.6418 | 0.3390 | 0.0119 | 0.0113 | +1.77 |
| A rs-ref seed1 | arm2 rep1 (jitter) | rho | 0.1145 | 0.1804 | 0.4431 | 0.0121 | 0.0118 | +3.91 |
| B rs-ref seed2 | arm2 rep1 (jitter) | mu_beta | -0.5344 | -0.5388 | 0.1284 | 0.0018 | 0.0020 | -1.67 |
| B rs-ref seed2 | arm2 rep1 (jitter) | mu_alpha | 0.7653 | 0.7505 | 0.3459 | 0.0093 | 0.0085 | -1.18 |
| B rs-ref seed2 | arm2 rep1 (jitter) | mu_logdelta | -0.9289 | -0.9501 | 0.5168 | 0.0136 | 0.0147 | -1.06 |
| B rs-ref seed2 | arm2 rep1 (jitter) | tau_beta | 0.2001 | 0.1989 | 0.1268 | 0.0029 | 0.0028 | -0.29 |
| B rs-ref seed2 | arm2 rep1 (jitter) | tau_alpha | 0.3503 | 0.3483 | 0.2198 | 0.0048 | 0.0049 | -0.29 |
| B rs-ref seed2 | arm2 rep1 (jitter) | tau_logdelta | 0.6205 | 0.6281 | 0.3387 | 0.0133 | 0.0125 | +0.41 |
| B rs-ref seed2 | arm2 rep1 (jitter) | rho | 0.1593 | 0.1643 | 0.4335 | 0.0113 | 0.0135 | +0.28 |
| C ref-ref (null) | arm2 rep1 (jitter) | mu_beta | -0.5333 | -0.5344 | 0.1278 | 0.0020 | 0.0018 | -0.38 |
| C ref-ref (null) | arm2 rep1 (jitter) | mu_alpha | 0.7519 | 0.7653 | 0.3342 | 0.0104 | 0.0093 | +0.96 |
| C ref-ref (null) | arm2 rep1 (jitter) | mu_logdelta | -0.9390 | -0.9289 | 0.5173 | 0.0153 | 0.0136 | +0.49 |
| C ref-ref (null) | arm2 rep1 (jitter) | tau_beta | 0.2040 | 0.2001 | 0.1264 | 0.0030 | 0.0029 | -0.93 |
| C ref-ref (null) | arm2 rep1 (jitter) | tau_alpha | 0.3518 | 0.3503 | 0.2233 | 0.0056 | 0.0048 | -0.20 |
| C ref-ref (null) | arm2 rep1 (jitter) | tau_logdelta | 0.6127 | 0.6205 | 0.3390 | 0.0119 | 0.0133 | +0.44 |
| C ref-ref (null) | arm2 rep1 (jitter) | rho | 0.1145 | 0.1593 | 0.4431 | 0.0121 | 0.0113 | +2.71 |
| A rs-ref seed1 | arm2 rep2 (twolag) | mu_beta | -0.4174 | -0.4185 | 0.1049 | 0.0012 | 0.0012 | -0.65 |
| A rs-ref seed1 | arm2 rep2 (twolag) | mu_alpha | 1.4750 | 1.4788 | 0.3687 | 0.0080 | 0.0084 | +0.33 |
| A rs-ref seed1 | arm2 rep2 (twolag) | mu_logdelta | -0.2086 | -0.2081 | 0.3329 | 0.0075 | 0.0080 | +0.04 |
| A rs-ref seed1 | arm2 rep2 (twolag) | tau_beta | 0.1539 | 0.1585 | 0.1169 | 0.0021 | 0.0022 | +1.51 |
| A rs-ref seed1 | arm2 rep2 (twolag) | tau_alpha | 0.3439 | 0.3413 | 0.2537 | 0.0064 | 0.0068 | -0.28 |
| A rs-ref seed1 | arm2 rep2 (twolag) | tau_logdelta | 1.0009 | 1.0157 | 0.3084 | 0.0079 | 0.0089 | +1.24 |
| A rs-ref seed1 | arm2 rep2 (twolag) | rho | -0.0423 | 0.0058 | 0.4311 | 0.0224 | 0.0188 | +1.65 |
| B rs-ref seed2 | arm2 rep2 (twolag) | mu_beta | -0.4197 | -0.4175 | 0.1036 | 0.0013 | 0.0015 | +1.08 |
| B rs-ref seed2 | arm2 rep2 (twolag) | mu_alpha | 1.4658 | 1.4772 | 0.3605 | 0.0088 | 0.0090 | +0.90 |
| B rs-ref seed2 | arm2 rep2 (twolag) | mu_logdelta | -0.2189 | -0.2092 | 0.3300 | 0.0078 | 0.0079 | +0.87 |
| B rs-ref seed2 | arm2 rep2 (twolag) | tau_beta | 0.1599 | 0.1596 | 0.1190 | 0.0022 | 0.0023 | -0.09 |
| B rs-ref seed2 | arm2 rep2 (twolag) | tau_alpha | 0.3503 | 0.3395 | 0.2599 | 0.0068 | 0.0071 | -1.10 |
| B rs-ref seed2 | arm2 rep2 (twolag) | tau_logdelta | 0.9895 | 1.0024 | 0.3194 | 0.0093 | 0.0086 | +1.02 |
| B rs-ref seed2 | arm2 rep2 (twolag) | rho | -0.0297 | -0.0232 | 0.4465 | 0.0232 | 0.0210 | +0.21 |
| C ref-ref (null) | arm2 rep2 (twolag) | mu_beta | -0.4174 | -0.4197 | 0.1049 | 0.0012 | 0.0013 | -1.25 |
| C ref-ref (null) | arm2 rep2 (twolag) | mu_alpha | 1.4750 | 1.4658 | 0.3687 | 0.0080 | 0.0088 | -0.77 |
| C ref-ref (null) | arm2 rep2 (twolag) | mu_logdelta | -0.2086 | -0.2189 | 0.3329 | 0.0075 | 0.0078 | -0.95 |
| C ref-ref (null) | arm2 rep2 (twolag) | tau_beta | 0.1539 | 0.1599 | 0.1169 | 0.0021 | 0.0022 | +1.94 |
| C ref-ref (null) | arm2 rep2 (twolag) | tau_alpha | 0.3439 | 0.3503 | 0.2537 | 0.0064 | 0.0068 | +0.68 |
| C ref-ref (null) | arm2 rep2 (twolag) | tau_logdelta | 1.0009 | 0.9895 | 0.3084 | 0.0079 | 0.0093 | -0.94 |
| C ref-ref (null) | arm2 rep2 (twolag) | rho | -0.0423 | -0.0297 | 0.4311 | 0.0224 | 0.0232 | +0.39 |
| A rs-ref seed1 | arm2 rep3 (fixed) | mu_beta | -0.6150 | -0.6131 | 0.1260 | 0.0016 | 0.0016 | +0.81 |
| A rs-ref seed1 | arm2 rep3 (fixed) | mu_alpha | 1.1710 | 1.1533 | 0.3177 | 0.0049 | 0.0047 | -2.61 |
| A rs-ref seed1 | arm2 rep3 (fixed) | mu_logdelta | -0.7762 | -0.7927 | 0.2761 | 0.0045 | 0.0045 | -2.60 |
| A rs-ref seed1 | arm2 rep3 (fixed) | tau_beta | 0.3152 | 0.3135 | 0.1308 | 0.0036 | 0.0033 | -0.37 |
| A rs-ref seed1 | arm2 rep3 (fixed) | tau_alpha | 0.3307 | 0.3306 | 0.2212 | 0.0047 | 0.0049 | -0.02 |
| A rs-ref seed1 | arm2 rep3 (fixed) | tau_logdelta | 0.2913 | 0.2941 | 0.1918 | 0.0047 | 0.0051 | +0.40 |
| A rs-ref seed1 | arm2 rep3 (fixed) | rho | 0.0708 | 0.0848 | 0.4451 | 0.0082 | 0.0094 | +1.12 |
| B rs-ref seed2 | arm2 rep3 (fixed) | mu_beta | -0.6122 | -0.6123 | 0.1239 | 0.0019 | 0.0015 | -0.07 |
| B rs-ref seed2 | arm2 rep3 (fixed) | mu_alpha | 1.1649 | 1.1733 | 0.3142 | 0.0053 | 0.0044 | +1.23 |
| B rs-ref seed2 | arm2 rep3 (fixed) | mu_logdelta | -0.7816 | -0.7744 | 0.2789 | 0.0054 | 0.0043 | +1.04 |
| B rs-ref seed2 | arm2 rep3 (fixed) | tau_beta | 0.3163 | 0.3121 | 0.1300 | 0.0034 | 0.0030 | -0.92 |
| B rs-ref seed2 | arm2 rep3 (fixed) | tau_alpha | 0.3293 | 0.3258 | 0.2229 | 0.0054 | 0.0043 | -0.51 |
| B rs-ref seed2 | arm2 rep3 (fixed) | tau_logdelta | 0.2929 | 0.3009 | 0.1930 | 0.0055 | 0.0050 | +1.07 |
| B rs-ref seed2 | arm2 rep3 (fixed) | rho | 0.0942 | 0.0948 | 0.4409 | 0.0085 | 0.0080 | +0.05 |
| C ref-ref (null) | arm2 rep3 (fixed) | mu_beta | -0.6150 | -0.6122 | 0.1260 | 0.0016 | 0.0019 | +1.14 |
| C ref-ref (null) | arm2 rep3 (fixed) | mu_alpha | 1.1710 | 1.1649 | 0.3177 | 0.0049 | 0.0053 | -0.85 |
| C ref-ref (null) | arm2 rep3 (fixed) | mu_logdelta | -0.7762 | -0.7816 | 0.2761 | 0.0045 | 0.0054 | -0.77 |
| C ref-ref (null) | arm2 rep3 (fixed) | tau_beta | 0.3152 | 0.3163 | 0.1308 | 0.0036 | 0.0034 | +0.21 |
| C ref-ref (null) | arm2 rep3 (fixed) | tau_alpha | 0.3307 | 0.3293 | 0.2212 | 0.0047 | 0.0054 | -0.19 |
| C ref-ref (null) | arm2 rep3 (fixed) | tau_logdelta | 0.2913 | 0.2929 | 0.1918 | 0.0047 | 0.0055 | +0.23 |
| C ref-ref (null) | arm2 rep3 (fixed) | rho | 0.0708 | 0.0942 | 0.4451 | 0.0082 | 0.0085 | +1.98 |

| set | comparisons | max abs z | mean z^2 (1 = pure MC noise, if MCSE is right) | share abs z < 3 | max abs diff / posterior SD |
|---|---|---|---|---|---|
| A rs-ref seed1 | 28 | 3.91 | 2.22 | 96% | 0.149 |
| B rs-ref seed2 | 28 | 1.69 | 0.80 | 100% | 0.043 |
| C ref-ref (null) | 28 | 2.71 | 1.00 | 100% | 0.101 |

Wall time (s), 4 chains, mini-size data (not representative of pilot size), mean of the two seeds: arm1 rep1 (paired): ref 20 / rs 20; arm2 rep1 (jitter): ref 24 / rs 32; arm2 rep2 (twolag): ref 28 / rs 33; arm2 rep3 (fixed): ref 16 / rs 21

**posterior-mean equivalence (rs-vs-ref mean z^2 <= 1.5 x max(1, null mean z^2); no |z| >= 5; max |diff| < 0.25 posterior SD): FAIL**

### (3) seed-level comparison: 6 seeds per model, same seeds, posterior mean per fit; Welch t on the 6 means (4 chains, 1000 + 2000)

| data | parameter | mean of means ref | mean of means rs | seed-to-seed SD ref | seed-to-seed SD rs | posterior SD | Welch t | p |
|---|---|---|---|---|---|---|---|---|
| arm1 rep1 | mu_beta | -0.5584 | -0.5580 | 0.0002 | 0.0007 | 0.0824 | +1.47 | 0.190 |
| arm1 rep1 | mu_alpha | 1.5451 | 1.5507 | 0.0078 | 0.0095 | 0.7406 | +1.12 | 0.292 |
| arm1 rep1 | mu_logdelta | -0.3536 | -0.3542 | 0.0085 | 0.0123 | 0.7136 | -0.10 | 0.923 |
| arm1 rep1 | tau_beta | 0.2219 | 0.2203 | 0.0026 | 0.0015 | 0.1054 | -1.32 | 0.222 |
| arm1 rep1 | tau_alpha | 0.4310 | 0.4307 | 0.0049 | 0.0046 | 0.3120 | -0.11 | 0.915 |
| arm1 rep1 | tau_logdelta | 0.5768 | 0.5671 | 0.0073 | 0.0105 | 0.3965 | -1.87 | 0.095 |
| arm1 rep1 | rho | -0.0106 | -0.0120 | 0.0032 | 0.0082 | 0.4430 | -0.39 | 0.711 |
| arm2 rep1 | mu_beta | -0.5337 | -0.5350 | 0.0008 | 0.0026 | 0.1278 | -1.15 | 0.294 |
| arm2 rep1 | mu_alpha | 0.7584 | 0.7658 | 0.0066 | 0.0099 | 0.3342 | +1.53 | 0.161 |
| arm2 rep1 | mu_logdelta | -0.9344 | -0.9288 | 0.0070 | 0.0132 | 0.5173 | +0.91 | 0.390 |
| arm2 rep1 | tau_beta | 0.2040 | 0.2014 | 0.0023 | 0.0026 | 0.1264 | -1.84 | 0.095 |
| arm2 rep1 | tau_alpha | 0.3476 | 0.3477 | 0.0065 | 0.0039 | 0.2233 | +0.00 | 0.999 |
| arm2 rep1 | tau_logdelta | 0.6249 | 0.6350 | 0.0089 | 0.0100 | 0.3390 | +1.86 | 0.093 |
| arm2 rep1 | rho | 0.1515 | 0.1670 | 0.0220 | 0.0133 | 0.4431 | +1.48 | 0.177 |

Max |t| = 1.87 over 14 tests (Bonferroni 5% level for 14 tests: p < 0.0036); smallest p = 0.093; max |difference of means| / posterior SD = 0.035.

**seed-level equivalence (no Welch p below the Bonferroni level 0.05/14): PASS**

## Interpretação, incluindo o que falhou

- **Verossimilhança e gradiente: idênticos até a precisão de máquina.** Erro relativo máximo de lp__ 3e-15 (96 avaliações), gradiente 6e-17, densidade só das priors exatamente igual (diferença 0). A mesma densidade posterior, o mesmo gradiente: o rs é o mesmo modelo. Com 3 threads, o resultado é igual ao de 1 thread dentro do mesmo erro.
- **Médias a posteriori: o critério que eu fixei para a parte (2) FALHOU, e isso fica registrado.** O critério (média de z² do rs-vs-ref não maior que 1,5 x max(1, média de z² do controle nulo); nenhum |z| >= 5; diferença máxima < 0,25 SD posterior) foi escrito depois de ver uma primeira rodada em que um |z| = 3,91 apareceu em `rho` (arm2 rep1, jitter), e antes de ver o controle nulo. No conjunto A (semente 1) a média de z² foi 2,22, acima de 1,5 x 1,0; o conjunto B (semente 2) deu 0,80 e o controle nulo 1,00, com |z| até 2,71 **no mesmo parâmetro e dataset**. O valor atípico vem do fit de referência da semente 1 (`rho` = 0,1145 contra 0,16-0,18 nos outros três fits desse dataset), não do rs. `rho` é fracamente identificado (SD posterior 0,44) e o MCSE por fit é otimista nele, como o próprio efficiency_report observa.
- **Por isso a parte (3) é o teste que decide**, porque mede o erro de Monte Carlo entre sementes em vez de estimá-lo: 6 sementes por modelo, 14 testes, nenhum p abaixo do nível de Bonferroni (menor p = 0,093), diferença máxima entre as médias de 0,035 SD posterior. Isto é evidência de equivalência dentro do erro MC para esses dois datasets; não é uma prova de igualdade de distribuições para todos os dados. A prova de que é o mesmo modelo é a parte (1) (densidade e gradiente idênticos); (2) e (3) mostram que o amostrador, com a mesma densidade, dá as mesmas médias dentro do ruído.
- Tempos no mini (N = 30): rs e referência são equivalentes ou o rs é um pouco mais lento (overhead de `reduce_sum` com poucos dados). O ganho de ~17-21% por gradiente do efficiency_report é com M = 10.000 linhas e não foi remedido aqui, para não rodar dados de tamanho do piloto.

## Testes registrados

`Rscript run_tests.R all` (sprint1, c2, sprint2) sobre o código de `pilot-prep`: 220 expectativas, 0 falhas, 0 erros, 0 pulados (12 min, `results/testes_r_all.txt`). Os testes usam `compile_models()` com o modelo de referência `m3_hier_r1.stan` (o padrão de `compile_models`), compilado com as novas flags nativas, e `fit_model()` com `init = 0.5`; portanto também cobrem essas duas mudanças para M3, C1 e C2. O modelo rs é coberto pelos scripts desta página, não por `run_tests.R`.
