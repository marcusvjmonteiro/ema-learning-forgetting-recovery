# Quarta célula exploratória (Estudo 2d): o negativo sobrevive a um desvio entre pessoas maior em α?

**Status:** especificação escrita em 2026-12-19, **antes** de qualquer ajuste desta célula, depois da grade exploratória da camada 2b sobre τα e τlogδ (`planejador/V2_sens_tau/`; `claude/p2-sensibilidade-tau-v2.md` no Project). Exploratória, posterior ao registro, **fora** do registro OSF SMZTQ. **Não rodada.** Código na branch local `validacao-v2` (sem push).

> **Nota de status (2026-12-23).** O status acima é o de 19/12 e fica como registro. Esta célula foi rodada depois como Estudo 2d (shards d1 e d2, 21/12/2026), e o resultado está na §6.5 do artigo. A especificação e as previsões estavam públicas no GitHub (branch `validacao-v2`, commit 22544e5) antes do primeiro ajuste; o push da branch já foi feito.


## 1. Pergunta e motivo
O τα = 0,25 dos estudos foi uma proposta sem base empírica (plano ADEMP). Na grade da camada 2b, com τα = 0,5 (τlogδ 0,5), o guia superior do Spearman de α fica acima do limiar registrado em random (0,725) e abaixo em fixed (0,602). Descontado o otimismo já medido (0,02 a 0,16), a camada 2b não decide se random atinge 0,70. Pergunta: **com τα = 0,5, o ajuste completo de random chega ao limiar registrado de 0,70?**

## 2. Desenho
- Igual ao Estudo 2 (tag `study2-v1`: gerador, M3, 4 cadeias, warmup 1000, sampling 2000, adapt_delta 0,95), exceto **τα = 0,5**.
- N = 100; T = 100; esquemas fixed e random; R = 25 por esquema (50 ajustes); semente mestra 20261221; cell_id 51 e 52.
- Parada fixa nas 50 réplicas; nada olhado antes. Regra de tempo como no 2c (15 min no primeiro ajuste em 4 vCPU → R = 20).

## 3. Previsões travadas (camada 2b, `sens_tau.csv`, semente 20261220, 2.000 pessoas)
Spearman de α: fixed **0,602**; random **0,725**. Spearman de log δ: fixed 0,651; random 0,668.

## 4. Leitura (declarada antes)
- **Principal:** Spearman de α incondicional de random com IC de Monte Carlo 95% inteiro ≥ 0,70 → "atinge"; inteiro < 0,70 → "não atinge"; senão "inconclusivo".
- Otimismo da camada 2b, por esquema: observado em [prev − 0,16 − 1,96·MCSE; prev − 0,02 + 1,96·MCSE] = "dentro do visto".
- Secundárias: random − fixed; convergência pelas duas regras; Spearman de log δ; Spearman condicional.

## 5. Custo
50 ajustes em T = 100: ≈ 4 a 6 h em 4 vCPU (2 shards de ≈ 2 a 3 h).

## 6. Ordem
Push pelo Marcus antes do primeiro ajuste; checagem técnica (`study2dcheck`); shards `d1 1 13 study2d`, `d2 14 25 study2d`; `Rscript analyze_study2d.R` só no fim.
