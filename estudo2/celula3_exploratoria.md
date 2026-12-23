# Terceira célula exploratória (Estudo 2c): o planejador fora do ponto do piloto, na região de teto

**Status:** especificação escrita em 2026-12-19, **antes** de qualquer ajuste desta célula (cópia de `claude/p2-celula3-validacao-especificacao.md` no Project, com a §7 atualizada para o código desta branch). Exploratória, posterior ao registro, **fora** do registro OSF SMZTQ. Nenhuma hipótese e nenhuma decisão de "apoiada". O artigo a declara como adição posterior ao registro e a reporta qualquer que seja o resultado. **Não rodada.** Código pronto na branch local `validacao-v2` (sem push). Rodar exige (1) o push público desta especificação, do código e das previsões pelo Marcus antes do primeiro ajuste, como no Estudo 2b, e (2) compute de 4 vCPU por shard.

> **Nota de status (2026-12-23).** O status acima é o de 19/12 e fica como registro. A branch `validacao-v2` já foi publicada no GitHub. Esta célula continua não rodada (artigo, §8.3).


## 1. Pergunta e motivo
A resposta da BRM (17/12) pergunta se a contribuição está "suficientemente desenvolvida e validada". Hoje o planejador foi comparado com ajustes bayesianos completos em um único ponto de parâmetros (β −0,5; α 1; δΔt 0,5; κ 0,7), com N = 100 e T = 100 ou 300. Duas perguntas, fora desse ponto:
- (a) **A ordem prevista pela informação esperada se mantém onde a §2.4 do manuscrito prevê que ela muda?** No ponto escolhido, a análise prevê que a sonda após cada ocorrência perde para a grade fixa em α (teto de Bernoulli; configuração 17 da grade C13g).
- (b) **O otimismo da camada 2b fica dentro do que se viu (0,02 a 0,16), e continua acompanhando a convergência?**

## 2. Desenho
- Mesmo gerador, mesmo ajuste e mesmo código do Estudo 2 (tag `study2-v1`: M3, 4 cadeias, warmup 1000, sampling 2000, adapt_delta 0,95; `R/` fora das configs e `stan/m3_hier_r1_rs.stan` idênticos).
- Valores verdadeiros: **β = 0,5; α = 1,5; δΔt = 0,25; κ = 0,7**; desvios entre pessoas e ρ como no Estudo 2 (τα 0,25, τlogδ 0,5, τβ 0,2, ρ 0). Índice de carga ακ/(δΔt) = 4,2. Ponto dentro da caixa validada da grade C13g (configuração 17).
- N = 100 pessoas; cerca de 100 prompts por pessoa.
- Três esquemas: `fixed` (T = 100), `random` (T = 100) e `eventcont` com **51 prompts regulares** (≈ 100,5 prompts por pessoa no total, pela camada 2b). Twolag fica de fora por custo.
- R = 25 réplicas por esquema (75 ajustes); semente mestra **20261220**; um fluxo por (esquema, réplica), como no Estudo 2.
- Parada fixa: as 75 réplicas; nenhum resultado olhado antes do fim.
- Regra de tempo, travada antes como no 2b: se o primeiro ajuste de um shard passar de 15 minutos em 4 vCPU, reduzir para R = 20 por esquema **antes** de olhar qualquer resultado e registrar aqui.

## 3. Previsões travadas antes de rodar
Calculadas em 19/12 com `emaconsequence` 0.1.0 (R 4.3.3), semente 20261219. Scripts e saídas: `planejador/V5_study2c/pred.R`, `pred2.R`, `cel3_curve.csv`.

**Camada 2 (analítica, por pessoa, orçamento equiparado):**

| Esquema | Prompts | SE(α) | W | CV | SE(α) relativo à grade fixa |
|---|---|---|---|---|---|
| fixed | 100,0 | 1,365 | 8,70 | 0,27 | 1,00 |
| random | 100,0 | 1,039 | 7,31 | 0,39 | 0,76 |
| eventcont | 101,0 | 1,799 | 1,81 | 0,55 | 1,32 |

**Camada 2b (Spearman de α previsto, 1.000 pessoas simuladas por orçamento):** fixed **0,290**; random **0,318**; eventcont (51 regulares, ≈ 100,5 prompts) **0,269**. Spearman de log δ previsto: 0,835; 0,829; 0,622.

**Em palavras:** random ≥ fixed > eventcont em α; a sonda perde exposição (W cai a cerca de um quinto) e ganha dispersão, e a perda domina. Todos os valores previstos ficam bem abaixo do limiar registrado de 0,70.

## 4. Leitura (declarada antes, nenhuma decisão formal)
Medida principal: Spearman de α incondicional (não convergido = 0), por esquema, média com MCSE; com R = 25 o MCSE esperado é de cerca de 0,024.
- **Otimismo dentro do visto:** observado em [prev − 0,16 − 1,96·MCSE; prev − 0,02 + 1,96·MCSE].
- **Otimismo maior que o visto:** observado abaixo desse intervalo. **Menor:** acima.
- **Ordem (pergunta a):** a ordem prevista "se mantém" se eventcont − fixed tiver intervalo de MC (95%) inteiro abaixo de 0; "inverte" se inteiro acima; "inconclusiva" caso contrário. Mesma leitura para random − fixed (prevista ≥ 0, diferença pequena: espera-se inconclusiva).

Secundárias, exploratórias: Spearman condicional aos convergidos, com n; convergência pelas duas regras; Spearman de log δ; correlação da crista μα–μlogδ; parâmetro pior nas falhas estritas.

## 5. Limites já conhecidos
Um ponto adicional não é uma curva. N, τ e ρ ficam fixos. Sem noite e sem prompts perdidos, como no Estudo 2. Um resultado favorável não vira garantia; um desfavorável vira rótulo mais forte no planejador e no texto.

## 6. Custo estimado
No Estudo 2 (T = 100), os ajustes levaram 4,5 a 7 minutos em 4 vCPU. Com 75 ajustes: cerca de 6 a 9 horas de compute; em 4 shards, cerca de 1,5 a 2,5 horas por shard.

## 7. Ordem das operações
1. Branch `validacao-v2` (de `study2b`, que descende da tag `study2-v1`); acréscimos: `R/study2c_config.R` (três esquemas; eventcont com T = 51), modos `check2c`/`study2c` em `run_study2.R` e `study2ccheck`/`study2c` em `run_shard.sh`, `analyze_study2c.R`, `planejador/V5_study2c/`.
2. **Push pelo Marcus** antes do primeiro ajuste (carimbo público).
3. Checagem técnica (`study2ccheck`, 2 réplicas, N = 30, cadeias curtas), não analisada.
4. Shards: `FROZEN_HASH=<commit> bash run_shard.sh c1 1 6 study2c`, `c2 7 12 study2c`, `c3 13 18 study2c`, `c4 19 25 study2c`; análise só depois das 75 réplicas (`Rscript analyze_study2c.R`), com conferência independente em Python.
