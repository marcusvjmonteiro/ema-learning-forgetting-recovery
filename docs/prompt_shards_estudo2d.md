# Prompt das sessões de execução do Estudo 2d (2 shards)

Estudo 2d: quarta célula exploratória, fora do registro OSF SMZTQ (`estudo2/celula4_tau_alpha.md`; τα = 0,5, fixed e random, R = 25, semente 20261221). Uma sessão por linha. Modelo: Haiku, esforço baixo, máquina com 4 vCPU. Repo: ema-learning-forgetting-recovery.

**Pré-condição:** a branch `validacao-v2` precisa estar no GitHub (push feito pelo Marcus ou com o pedido dele) antes de abrir as sessões. É o carimbo público da especificação e das previsões, anterior a qualquer ajuste.

**Ordem:** abrir a sessão 1 primeiro. Ela roda a checagem técnica e só depois o shard. Abrir a sessão 2 quando a sessão 1 relatar "checagem técnica: done".

| Sessão | LABEL | REP_FROM | REP_TO | Checagem técnica antes |
|---|---|---|---|---|
| 1 | d1 | 1 | 13 | sim (label dchk) |
| 2 | d2 | 14 | 25 | não |

FROZEN = 22544e5bd70f937206503a186c5fb72ec607bd9b

```
Você é uma sessão de EXECUÇÃO do Estudo 2d do artigo P2 (célula exploratória, especificação estudo2/celula4_tau_alpha.md). Você NÃO decide nada: só executa os comandos abaixo, em ordem, e relata. Se qualquer coisa fugir do roteiro (erro, comando diferente do esperado, hash diferente), PARE e relate o texto exato do erro.

Variáveis desta sessão: FROZEN=22544e5bd70f937206503a186c5fb72ec607bd9b ; LABEL=<d1|d2> ; REP_FROM=<1|14> ; REP_TO=<13|25> ; CHECK=<sim|não>

Regras: não edite nenhum arquivo de código nem de configuração. Não abra nem resuma os CSVs de resultado e não interprete nada (as previsões estão travadas e nada pode ser olhado antes do fim). Antes de instalar qualquer coisa, liste o que será baixado e de onde. No relatório final, liste tudo o que foi instalado e qualquer comando que o classificador de segurança tenha negado.

0. Rode `nproc`. Se imprimir menos de 4, PARE e relate.
1. git fetch origin validacao-v2 && git checkout $FROZEN   (confirme que `git rev-parse HEAD` imprime exatamente $FROZEN)
2. bash setup_cloud.sh   (guarde a saída das versões; se falhar, pare e relate)
3. Só se CHECK=sim:
   export FROZEN_HASH=$FROZEN
   setsid nohup bash run_shard.sh dchk 1 2 study2dcheck > shard_check.out 2>&1 &
   Repita `sleep 120; grep -E '"(files_done|files_total|status|first_error)"' STATUS.json` até status = done ou failed. Se failed, PARE e relate o STATUS.json inteiro e as últimas 40 linhas de results/shard_dchk/run.log. Se done, escreva na conversa a linha "checagem técnica: done", rode `git checkout -q $FROZEN` e siga.
4. export FROZEN_HASH=$FROZEN
   setsid nohup bash run_shard.sh $LABEL $REP_FROM $REP_TO study2d > shard.out 2>&1 &
   Anote a hora do lançamento (date -u). Se `setsid` for negado, use a execução em segundo plano nativa da ferramenta com o mesmo comando e anote isso.
5. Regra de tempo (travada na especificação): 16 minutos depois do lançamento, rode `ls results/study2d/*.csv 2>/dev/null | wc -l`. Se imprimir 0, o primeiro ajuste passou de 15 minutos: mate o supervisor e o R (`pkill -f run_shard.sh; pkill -f run_study2.R`), espere 30 s, rode `cat STATUS.json` e PARE, relatando "regra de tempo acionada" com a hora do lançamento. Não mude nada.
6. Espera: repita `sleep 540; grep -E '"(files_done|files_total|status|time_utc|attempts|first_error)"' STATUS.json` até status = done ou failed. Entre checagens, não faça mais nada e não imprima mais que essas linhas. O supervisor atualiza o STATUS.json a cada 30 min, então time_utc parado por menos de 45 min é normal. Se ficar parado por mais de 45 min e o status não for done/failed, o supervisor morreu: reexecute o comando do passo 4 (é idempotente e retoma de onde parou), no máximo 6 vezes, e anote cada relançamento com a hora.
7. Ao terminar, imprima o STATUS.json inteiro e `git ls-remote origin study2d-shard-$LABEL`. Não rode nenhuma análise (analyze_study2d.R é rodado em outra sessão, só depois dos dois shards).
8. Não faça commit nem push de nada: só o run_shard.sh faz.
```

Depois dos dois shards: a análise (`Rscript analyze_study2d.R`) e a conferência independente em Python ficam para uma sessão que não rodou os shards, como nos Estudos 2 e 2b.
