# Segunda célula exploratória (Estudo 2b): o planejador acerta a inclinação em T?

**Status:** especificação, escrita em 2026-12-09 **antes** de qualquer ajuste da célula. Exploratória, posterior ao registro, **fora** do registro OSF SMZTQ. Nenhuma hipótese e nenhuma decisão de "apoiada". O artigo a declara como adição posterior ao registro e a reporta qualquer que seja o resultado.

## 1. Pergunta
A camada 2b (`prompts_needed()`) foi comparada com ajustes bayesianos completos em uma célula só (N = 100, cerca de 100 sinais por pessoa) e ficou acima do observado em 0,03 a 0,09 (média 0,06; 0,02 a 0,04 entre convergidos). Cinco pontos numa célula calibram o **nível**, não a **inclinação em T**. A pergunta: com 3 vezes mais sinais por pessoa, o Spearman observado de α segue a curva prevista menos o desvio visto em T = 100, ou o desvio muda?

## 2. Desenho
- Mesmo gerador, mesmos valores verdadeiros, mesmo ajuste do Estudo 2 (M3, 4 cadeias, warmup 1000, sampling 2000, adapt_delta 0,95), mesmo código dos ajustes (R/, stan/ idênticos ao tag `study2-v1`).
- N = 100 pessoas, **T = 300** prompts regulares por pessoa, sem sonda.
- Dois esquemas: `fixed` e `random` (o contraste registrado do Estudo 2). `twolag` e `eventcont` ficam de fora por custo.
- R = 25 réplicas por esquema; semente mestra 20261210; cell_id 31 (fixed300) e 32 (random300); um fluxo por (esquema, réplica), como no Estudo 2.
- Parada fixa: as 50 réplicas, sem olhar resultados antes do fim (os branches dos shards só são abertos depois que todos terminarem).

## 3. Previsões travadas antes de rodar
Camada 2b (`emaconsequence` 0.1.0.9000, valores verdadeiros do Estudo 2, 1000 pessoas simuladas por orçamento, semente 20261209; `planejador/V5_study2/v5_curve.csv`):

| Esquema | Previsto em T = 100 | Observado em T = 100 (todos os ajustes) | Previsto em T = 300 | Previsto − desvio (0,03 a 0,09) em T = 300 |
|---|---|---|---|---|
| fixed | 0,376 | 0,308 | 0,472 | 0,38 a 0,44 |
| random | 0,487 | 0,453 | 0,644 | 0,55 a 0,61 |

Contraste random − fixed previsto em T = 300: +0,172 (T = 100: previsto +0,111, observado +0,145).

## 4. Leitura (declarada antes, nenhuma decisão formal)
Medida principal: Spearman de α incondicional (ajuste não convergido conta 0, como no Estudo 2), por esquema, média com MCSE. Para cada esquema, com `prev` a previsão em T = 300:
- **desvio mantido:** observado dentro de [prev − 0,09 − 1,96·MCSE; prev − 0,03 + 1,96·MCSE];
- **desvio cresce** (a camada 2b fica mais otimista em T maior): observado abaixo desse intervalo;
- **desvio encolhe:** observado acima.

Com R = 25 o MCSE esperado é cerca de 0,024 (SD de 0,12 entre réplicas, como no Estudo 2); o intervalo de leitura tem então largura aproximada 0,15. A célula distingue "desvio de 0,03 a 0,09" de "desvio de 0,15 ou mais", mas **não** distingue 0,03 de 0,09. Os limites 0,03 e 0,09 são os extremos observados em T = 100 e são escolhidos antes desta rodada.

Secundárias, também exploratórias e declaradas antes: (i) Spearman condicional aos convergidos pela regra de localização, com n; (ii) convergência pelas duas regras (localização e estrita); (iii) ganho observado de T = 100 para T = 300 por esquema, contra o previsto (+0,096 em fixed, +0,157 em random), com a ressalva de que as células de T = 100 são independentes e de outra rodada; (iv) correlação da crista μα–μlog δ e log δ (mesmas medidas do Estudo 2). Nada disso é testado contra limiar.

## 5. Limites já conhecidos
Uma célula adicional (N = 100) com um único T = 300 dá **dois** pontos de inclinação por esquema (T = 100 e T = 300), não uma curva; N e os valores verdadeiros ficam fixos. A célula não valida a camada 2b fora desses valores. Resultado favorável não vira garantia; resultado desfavorável vira correção ou rótulo mais forte no planejador.

## 6. Código e ordem das operações
1. Branch `study2b` a partir do tag `study2-v1`; acréscimos: `R/study2b_config.R` (cfg com os dois esquemas), modo `study2b` em `run_study2.R` e em `run_shard.sh` (branches `study2b-shard-<rótulo>`, saída `results/study2b`), `analyze_study2b.R`. R/, stan/ iguais ao `study2-v1` (verificado por `git diff`).
2. Checagem técnica do pipeline (2 réplicas, N = 30, cadeias curtas), não analisada.
3. Esta especificação e as previsões são commitadas e **empurradas pelo Marcus antes** de lançar os shards (carimbo público, como a previsão do Estudo 2).
4. Shards em sessões separadas; análise só depois das 50 réplicas, com conferência independente em Python como no Estudo 2.

## 7. Custo
Medido nesta sessão (VM de 2 vCPU, 4 cadeias em paralelo, ajuste registrado, N = 100, T = 300, esquema random): 20 minutos depois do início do ajuste, três cadeias estavam entre 90 e 300 das 2.000 iterações de amostragem, a 60 a 76 iterações por minuto, e a quarta ainda estava no warmup. O ajuste foi interrompido antes de terminar; o tempo total é **estimado**: cerca de 45 a 55 minutos por ajuste em 2 vCPU, **cerca de 23 a 28 minutos em 4 vCPU** (as cadeias deixam de dividir núcleos). Em T = 100 os ajustes do Estudo 2 levaram 4,5 a 7 minutos (média por esquema 279 a 428 s); T = 300 custa cerca de 4 a 5 vezes mais, não 3.

| Configuração | Ajustes por shard | Tempo por shard (4 vCPU) | Tempo por shard (2 vCPU) |
|---|---|---|---|
| 4 shards (réplicas 1–6, 7–12, 13–18, 19–25) | 12 a 14 | 5 a 6,5 h | 10 a 13 h |
| 2 shards | 25 | 10 a 12 h | 19 a 23 h |

O primeiro ajuste de cada shard confirma o tempo real; se passar de 35 minutos em 4 vCPU, reduzir para R = 20 por esquema (MCSE esperado cerca de 0,027) **antes** de olhar qualquer resultado e registrar a mudança aqui. A checagem técnica (modo `check2b`, 2 réplicas por esquema, N = 30, T = 80, cadeias curtas) rodou sem falhas em 2026-12-09 e não é analisada.
