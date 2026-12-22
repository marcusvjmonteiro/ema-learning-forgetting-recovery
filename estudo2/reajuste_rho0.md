# Reajuste com ρ fixado em 0 (exploratório, manuscrito v2)

**Status:** especificação escrita em 2026-12-19, **antes** de qualquer reajuste. Exploratória, posterior ao registro, **fora** do registro OSF SMZTQ. Nenhuma hipótese e nenhuma decisão de "apoiada"; o artigo reporta o resultado qualquer que seja. **Não rodada.** Código na branch local `validacao-v2` (sem push).

## 1. Pergunta e motivo
O parecer simulado da BRM (`claude/p2-parecer-brm-v1.md`, Problema maior 4) aponta que o resultado negativo pode misturar um limite de **informação** com um limite de **computação**: um ajuste não convergido conta como 0 na medida registrada, e no diagnóstico 23b a convergência estrita falhou sobretudo por ρ, um parâmetro de incômodo. A decisão 2 de 09/12 adiou a sensibilidade ao prior de τ (23c); este reajuste não a substitui, só remove ρ.
- (a) **Quanto do Spearman de α incondicional sobe quando ρ sai do modelo**, nos mesmos dados?
- (b) **Entre réplicas que convergem nos dois ajustes, o Spearman condicional muda?** Se não muda, o limite entre os convergidos é de informação; o que sobe no incondicional é convergência.

## 2. Desenho
- Modelo: `stan/m3_hier_r1_rs_rho0.stan`, idêntico a `m3_hier_r1_rs.stan` (tag `study2-v1`) exceto pela remoção de ρ e da sua priori (covariância diagonal de α e log δ). Como o valor gerador é ρ = 0, este modelo está corretamente especificado nesses dados e é **favorecido**: o reajuste mede um limite superior do ganho possível por remover ρ, não uma prática recomendável em dados reais.
- Dados: **os mesmos** dos Estudos 2 e 2b. Mesmas sementes mestras e `cell_id` (`R/refit_rho0_config.R`), logo `simulate_panel()` regenera painéis idênticos e `rep_seed()` dá a mesma semente do amostrador.
- Ajuste: 4 cadeias, warmup 1000, sampling 2000, adapt_delta 0,95 (os registrados).
- **Primário:** Estudo 2, esquemas fixed e random, réplicas **1 a 50** de cada (100 reajustes). Subconjunto fixado antes por custo; com pares nas mesmas réplicas, o MCSE da diferença pareada fica bem abaixo do MCSE de cada braço.
- **Secundário:** Estudo 2b (T = 300), fixed e random, todas as 25 réplicas (50 reajustes).
- Convergência: as mesmas duas regras; a estrita passa a valer sobre os **seis** parâmetros populacionais (ρ saiu). A regra de localização (três médias) é idêntica e é a usada na medida principal.

## 3. Nada a prever numericamente
Não há previsão do planejador para este modelo. A leitura é pareada contra o ajuste registrado nas mesmas réplicas.

## 4. Leitura (declarada antes)
Medida principal: diferença pareada (ρ0 − registrado) no Spearman de α incondicional, por esquema, média e MCSE.
- **Limite de informação:** diferença condicional entre réplicas convergidas nos dois ajustes com IC 95% dentro de ±0,03. Nesse caso o ganho incondicional é atribuído à convergência.
- **Limite também computacional:** diferença condicional com IC inteiro acima de +0,03.
- Para o Estudo 2: o reajuste reduz a vantagem de random sobre fixed? Reporta-se random − fixed nos dois ajustes, com MCSE.
Secundárias: convergência pelas duas regras; Spearman de log δ; NRMSE de α.

## 5. Limites
ρ = 0 é a verdade geradora; em dados reais ρ não é conhecido. O reajuste não testa outras reparametrizações (prior de τ, cadeias mais longas). Subconjunto de 50 réplicas no Estudo 2.

## 6. Custo
Estudo 2 (T = 100): 4,5 a 7 min por ajuste em 4 vCPU → 100 ajustes ≈ 8 a 12 h (4 shards de ≈ 2 a 3 h). Estudo 2b (T = 300): ≈ 23 a 28 min por ajuste em 4 vCPU → 50 ajustes ≈ 19 a 23 h (4 shards de ≈ 5 a 6 h) [p2-celula2-exploratoria-especificacao §7]. Sem ρ o ajuste deve ficar algo mais rápido; não medido.

## 7. Ordem das operações
1. Commit desta especificação, do modelo, da config, dos modos `checkrho0`/`rho0s2`/`rho0s2b` em `run_study2.R` e `run_shard.sh` e de `analyze_refit_rho0.R` (branch `validacao-v2`).
2. **Push pelo Marcus** antes do primeiro reajuste (carimbo público).
3. Checagem técnica (`rho0check`), não analisada.
4. Shards: `FROZEN_HASH=<commit> bash run_shard.sh r1 1 25 rho0s2`, `r2 26 50 rho0s2`, `b1 1 13 rho0s2b`, `b2 14 25 rho0s2b`.
5. Análise só depois de todos: `Rscript analyze_refit_rho0.R results/rho0_study2 results/study2 study2` (e o mesmo para 2b), com os CSVs registrados das branches `study2-shard-*` e `study2b-shard-*` em `results/study2` e `results/study2b`.
