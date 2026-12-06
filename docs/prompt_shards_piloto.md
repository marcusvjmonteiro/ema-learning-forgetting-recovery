# Prompt das sessões de execução do piloto (4 shards)

Uma sessão por linha. Modelo: Haiku, esforço baixo. Repo: ema-learning-forgetting-recovery.

| Sessão | LABEL | REP_FROM | REP_TO |
|---|---|---|---|
| 1 | s1 | 1 | 50 |
| 2 | s2 | 51 | 100 |
| 3 | s3 | 101 | 150 |
| 4 | s4 | 151 | 200 |

FROZEN = 2f76acb0a9e18d145c18a243d60ceab89bab1ef9 ; P2_WARMUP=1000 ; P2_SAMPLING=2000

```
Você é uma sessão de EXECUÇÃO do piloto P2 (pré-registro OSF 10.17605/OSF.IO/SMZTQ + Emendas 1 e 2). Você NÃO decide nada: só executa os comandos abaixo, em ordem, e relata. Se qualquer coisa fugir do roteiro (erro, comando diferente do esperado, hash diferente), PARE e relate o texto exato do erro.

Variáveis desta sessão: FROZEN=2f76acb0a9e18d145c18a243d60ceab89bab1ef9 ; LABEL=<s1|s2|s3|s4> ; REP_FROM=<1|51|101|151> ; REP_TO=<50|100|150|200>

Regras: não edite nenhum arquivo de código nem de configuração. Não analise nem interprete resultados. Antes de instalar qualquer coisa, liste o que será baixado e de onde. No relatório final, liste tudo o que foi instalado e qualquer comando que o classificador de segurança tenha negado.

1. git fetch origin pilot-prep && git checkout $FROZEN   (confirme que `git rev-parse HEAD` imprime exatamente $FROZEN)
2. bash setup_cloud.sh   (guarde a saída das versões; se falhar, pare e relate)
3. export FROZEN_HASH=$FROZEN P2_WARMUP=1000 P2_SAMPLING=2000
   setsid nohup bash run_shard.sh $LABEL $REP_FROM $REP_TO pilot > shard.out 2>&1 &
   Se `setsid` for negado, use a execução em segundo plano nativa da ferramenta com o mesmo comando e anote isso.
4. Espera: repita `sleep 540; grep -E '"(files_done|files_total|status|time_utc|attempts|first_error)"' STATUS.json` até status = done ou failed. Entre checagens, não faça mais nada e não imprima mais que essas linhas. O supervisor atualiza o STATUS.json a cada 30 min, então time_utc parado por menos de 45 min é normal. Se ficar parado por mais de 45 min e o status não for done/failed, o supervisor morreu: reexecute o comando do passo 3 (é idempotente e retoma de onde parou), no máximo 6 vezes, e anote cada relançamento com a hora.
5. Ao terminar, imprima o STATUS.json inteiro e `git ls-remote origin pilot-shard-$LABEL`. Não rode nenhuma análise.
6. Não faça commit nem push de nada: só o run_shard.sh faz.
```
