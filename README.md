# Galaxy Simulator – paralelização com OpenMP

Trabalho de paralelização do **Problema D (Galaxy Simulator)** da 14ª Maratona de Programação Paralela (SBAC-PAD & WSCAD 2019), feito em C com OpenMP.

**Grupo:** Gabriel Coelho, Arthur Tupynambá, Felipe Sakuma e Rodrigo Rampazzo.

## Conteúdo do repositório

| Pasta/arquivo | O que é |
|---|---|
| `original/galaxy/` | Código sequencial fornecido pela maratona, sem alterações |
| `src/barnes_hut.c` | Nossa versão: o mesmo arquivo compila a versão sequencial e a paralela (as partes OpenMP ficam dentro de `#ifdef _OPENMP`) |
| `Makefile` | Compilação |
| `scripts/` | Scripts de validação, benchmark e geração dos gráficos |
| `results/` | Resultados das medições |
| `docs/llm-usage.md` | Registro do uso de LLM e dos prompts |

## 1. Problema e análise do código sequencial

O programa simula N estrelas em duas dimensões. Cada estrela tem massa, posição `(x, y)` e velocidade `(u, v)`. As estrelas se atraem pela lei da gravitação de Newton.

Calcular diretamente todas as interações exige O(N²) operações por passo. O algoritmo **Barnes-Hut** organiza as partículas em uma quadtree. Quando `theta < 0.5`, o cálculo aproxima um grupo distante por sua massa e centro de massa. O custo típico é cerca de O(N log N), mas depende da distribuição das partículas e da árvore formada.

Em cada passo, o simulador executa cinco etapas.

1. Constrói a quadtree com as posições atuais.
2. Calcula a massa total e o centro de massa de cada nó.
3. Calcula a força sobre cada partícula percorrendo a árvore.
4. Atualiza velocidade e posição de cada partícula (com "rebote" nas bordas).
5. Libera a árvore.

O programa lê a entrada (N, os N registros `massa x y u v` e o número de passos) e imprime a soma das velocidades e o centro de massa.

**Onde está o custo.** O perfil sequencial usou 100.000 partículas e 100 passos na máquina da seção 4.
A tabela apresenta uma execução com `--profile`. Os tempos acumulados de cada etapa incluem a instrumentação.

| Etapa | Tempo (s) | % do total |
|---|---:|---:|
| Construção da árvore | 2,224 | 4,0% |
| Massas e centros de massa | 1,408 | 2,5% |
| **Cálculo das forças** | **51,662** | **91,9%** |
| Atualização das partículas | 0,043 | 0,1% |
| Liberação da árvore | 0,872 | 1,6% |
| Total | 56,209 | 100% |

O cálculo das forças domina essa execução e é o principal alvo da paralelização.
Uma única execução não caracteriza a variação entre medições. [Dados do perfil](results/maquina-20261203-100000-static/profile-seq.txt)

## 2. Estratégia de paralelização

Usamos paralelismo de dados em memória compartilhada. O OpenMP distribui as partículas entre as threads da equipe.

| Etapa | Como ficou |
|---|---|
| Construção da árvore | Sequencial. Cada inserção altera nós compartilhados, e paralelizar exigiria travas ou uma árvore diferente. |
| Massas e centros de massa | Sequencial. Cada nó depende dos filhos. |
| **Cálculo das forças** | `#pragma omp parallel for`, uma iteração por partícula. |
| Atualização das partículas | `#pragma omp parallel for schedule(static)`. |
| Liberação da árvore | Sequencial. |

**Sincronização.** Durante o cálculo das forças, as threads apenas leem a árvore e as posições. Cada iteração escreve em `force_x[i]` e `force_y[i]` da própria partícula. Assim, essas escritas não precisam de `critical` ou `atomic`. A barreira implícita ao fim do `parallel for` conclui os cálculos antes da atualização das posições. A atualização também termina antes da liberação da árvore. Os passos permanecem sequenciais porque cada passo depende do estado produzido pelo anterior.

**Balanceamento de carga.** O custo por partícula varia conforme a travessia da árvore. O laço das forças usa `schedule(runtime)`, com `guided,64` como padrão. O escalonamento `guided` distribui blocos que diminuem ao longo da execução. Também é possível usar `static` ou `dynamic,16` pela variável `OMP_SCHEDULE`. Os resultados dos três escalonamentos estão na seção 6.

**Resultado esperado.** Construção, agregação e liberação ficam sequenciais, então pela Lei de Amdahl o ganho tem um teto (seção 7).

## 3. Compilação e execução

Precisa de Linux (ou WSL), GCC com OpenMP e Make.

```bash
make                        # compila as duas versões
make run-seq                # compila e executa a versão sequencial
OMP_NUM_THREADS=4 make run-omp  # compila e executa a versão paralela
```

Os alvos de execução usam `original/galaxy/galaxy.in` por padrão. Essa entrada tem 100.000 partículas e 100 passos, portanto a execução sequencial pode demorar. Para uma execução curta, use `make run-seq INPUT=tests/sample.in ARGS='--steps 10'`. A entrada também pode vir por `stdin` (`bin/galaxy_seq < arquivo.in`).

Opções úteis: `--steps N` (troca o número de passos da entrada), `--profile` (tempo por etapa) e `--state ARQ` (salva posições e velocidades finais, usado na validação).

Para reproduzir a medição com 100.000 partículas e escalonamento dinâmico, execute o comando abaixo.

```bash
INPUT=original/galaxy/galaxy.in REPETITIONS=5 OMP_SCHEDULE='dynamic,16' THREADS='1 2 4 8 16' \
  OUTPUT=results/nome-do-experimento bash scripts/benchmark.sh
```

Ele salva os tempos de cada execução (`raw.csv`), média, desvio, speedup e eficiência (`summary.csv`), o ambiente (`environment.txt`) e os gráficos (`figures.svg`).

### Validação

`make validate` compara nossa versão sequencial com o código original em alguns casos pequenos, e compara a versão OpenMP com a sequencial (saída e posição/velocidade de todas as partículas) para 1, 2, 4 e 8 threads e os três tipos de escalonamento. Todas as combinações passaram na nossa máquina local.

**Observação:** o exemplo do enunciado em PDF (3 partículas, 1000 passos) mostra a saída `-13.109914 -6.611076 / 0.509590 0.580083`, mas o código original fornecido produz `4.35284 4.05048 / 0.39964 0.16299`. A nossa versão reproduz exatamente a saída do código original. Não descobrimos a causa da diferença com o PDF, então tomamos o código original como referência.

## 4. Ambiente de testes

- CPU: AMD Ryzen 7 7435HS, 8 núcleos e 16 threads lógicas.
- Memória: 62 GiB visíveis ao sistema.
- Sistema: Linux Mint 22.2, kernel 6.14.0-33-generic.
- Compilador: GCC 13.3.0.
- Flags: `-D_POSIX_C_SOURCE=200809L -O3 -march=native -std=c11 -Wall -Wextra -Wpedantic -ffp-contract=off`, com `-fopenmp` na versão paralela e `-lm` na ligação.
- OpenMP: `OMP_DYNAMIC=FALSE`, `OMP_PROC_BIND=close` e `OMP_PLACES=cores`. Cada experimento registra `OMP_SCHEDULE` em `environment.txt`.

## 5. Metodologia

- **Entrada:** `original/galaxy/galaxy.in` contém 100.000 partículas e 100 passos.
- **O que é medido:** o laço completo da simulação (construção da árvore, forças, atualização e liberação, em todos os passos). Ficam de fora a leitura da entrada e a escrita do resultado. O tempo é de parede (`CLOCK_MONOTONIC`).
- **Repetições:** aquecimento por configuração e cinco execuções medidas por configuração. Reportamos **média e desvio padrão amostral**.
- **Ordem:** as configurações são intercaladas a cada repetição, para uma não ser sempre favorecida pelo estado do sistema.
- **Speedup e eficiência:** `S(p) = T_seq / T_p` e `E(p) = S(p) / p`. `T_seq` é a média da versão sequencial, e `T_p` é a média da versão OpenMP com `p` threads. A execução OpenMP com uma thread permite observar o custo adicional em relação à versão sequencial.
- **Escalabilidade:** para cada entrada, variar apenas a quantidade de threads caracteriza uma análise de escalabilidade forte. Comparar entradas de tamanhos diferentes permite observar o efeito do tamanho do problema.
- **Checagem de resultado:** no aquecimento, o script compara a saída e o estado completo com a versão sequencial. Em cada execução medida, ele compara a saída com a referência.

A campanha usou 1.000, 10.000 e 100.000 partículas, com 100 passos por entrada. Foram medidas 1, 2, 4, 8 e 16 threads para `static`, `dynamic,16` e `guided,64`. As entradas menores usam as primeiras partículas da entrada original.

## 6. Resultados

A tabela reúne as medições por entrada e escalonamento. Cada pasta contém `input.in`, `raw.csv`, `summary.csv`, `figures.svg`, `methodology.txt` e `environment.txt`.

| Partículas | `static` | `dynamic,16` | `guided,64` |
|---|---|---|---|
| 1.000 | [Resultados](results/maquina-20261203-1000-static/) | [Resultados](results/maquina-20261203-1000-dynamic-16/) | [Resultados](results/maquina-20261203-1000-guided-64/) |
| 10.000 | [Resultados](results/maquina-20261203-10000-static/) | [Resultados](results/maquina-20261203-10000-dynamic-16/) | [Resultados](results/maquina-20261203-10000-guided-64/) |
| 100.000 | [Resultados](results/maquina-20261203-100000-static/) | [Resultados](results/maquina-20261203-100000-dynamic-16/) | [Resultados](results/maquina-20261203-100000-guided-64/) |

Cada `summary.csv` contém a tabela completa de tempo médio, desvio padrão, speedup e eficiência. Cada `figures.svg` apresenta os três gráficos da respectiva campanha.

Para 100.000 partículas, os resultados foram:

| Escalonamento | Versão | Threads | Tempo médio (s) | Desvio (s) | Speedup | Eficiência |
|---|---|---:|---:|---:|---:|---:|
| static | Sequencial | 1 | 54,738 | 2,018 | 1,00 | 1,00 |
| static | OpenMP | 1 | 54,945 | 2,013 | 1,00 | 1,00 |
| static | OpenMP | 2 | 29,342 | 0,973 | 1,87 | 0,93 |
| static | OpenMP | 4 | 17,476 | 0,576 | 3,13 | 0,78 |
| static | OpenMP | 8 | 12,074 | 0,200 | 4,53 | 0,57 |
| static | OpenMP | 16 | 10,997 | 0,148 | 4,98 | 0,31 |
| dynamic,16 | Sequencial | 1 | 54,471 | 1,776 | 1,00 | 1,00 |
| dynamic,16 | OpenMP | 1 | 55,476 | 2,664 | 0,98 | 0,98 |
| dynamic,16 | OpenMP | 2 | 33,271 | 1,154 | 1,64 | 0,82 |
| dynamic,16 | OpenMP | 4 | 17,469 | 0,644 | 3,12 | 0,78 |
| dynamic,16 | OpenMP | 8 | 11,346 | 0,513 | 4,80 | 0,60 |
| dynamic,16 | OpenMP | 16 | 9,707 | 0,697 | 5,61 | 0,35 |
| guided,64 | Sequencial | 1 | 55,158 | 0,487 | 1,00 | 1,00 |
| guided,64 | OpenMP | 1 | 54,698 | 0,473 | 1,01 | 1,01 |
| guided,64 | OpenMP | 2 | 29,524 | 0,379 | 1,87 | 0,93 |
| guided,64 | OpenMP | 4 | 17,500 | 0,459 | 3,15 | 0,79 |
| guided,64 | OpenMP | 8 | 11,554 | 0,167 | 4,77 | 0,60 |
| guided,64 | OpenMP | 16 | 10,101 | 0,078 | 5,46 | 0,34 |

![Comparação dos escalonamentos para 100.000 partículas, com tempo, speedup e eficiência](results/comparacao-100000.svg)

No gráfico de speedup, a linha cinza representa o ganho linear ideal. A linha roxa apresenta a previsão de Amdahl com 8,0% de tempo sequencial. No gráfico de eficiência, a linha cinza representa 100%.

## 7. Discussão e limitações

**Tempo e eficiência.** Com 100.000 partículas, o maior speedup medido foi 5,61x, com 16 threads e `dynamic,16`. A eficiência foi 0,35. Com 8 threads, `dynamic,16` atingiu 4,80x e eficiência 0,60. As 16 threads compartilham 8 núcleos físicos. A redução da eficiência também pode envolver custos de sincronização, escalonamento e acesso à memória.

Para 1.000 partículas, o menor tempo médio foi 0,0399 s, com 8 threads e `dynamic,16`. Para 10.000, foi 0,5861 s, com 16 threads e `guided,64`. As diferenças entre escalonamentos variam com a entrada e a quantidade de threads. Cada campanha tem sua própria referência sequencial. Os dados não isolam a causa de cada diferença.

### Speedup teórico e medido

A lei de Amdahl considera uma entrada fixa, divisão perfeita do trabalho paralelo e ausência de custos de sincronização e escalonamento.
No perfil dos 100 passos da seção 1, construção, agregação e liberação da árvore somam cerca de 8,0% do tempo.
Usando essa fração sequencial, o modelo prevê `S(p) = 1 / (0,08 + 0,92/p)`.
A coluna de ganho linear mostra a referência ideal para uma aplicação inteiramente paralelizável.

| Threads | Ganho linear | Previsão de Amdahl | Speedup medido (100 passos, `dynamic,16`) |
|---:|---:|---:|---:|
| 1 | 1,00 | 1,00 | 0,98 |
| 2 | 2,00 | 1,85 | 1,64 |
| 4 | 4,00 | 3,23 | 3,12 |
| 8 | 8,00 | 5,13 | 4,80 |
| 16 | 16,00 | 7,27 | 5,61 |

Com essa fração sequencial arredondada, o limite teórico é `1 / 0,08 = 12,5`.
Com oito threads, o speedup medido de 4,80 fica abaixo da previsão de 5,13.
Essa previsão é aproximada, pois utiliza um único perfil e desconsidera os custos adicionais da execução paralela.
As medições não isolam o efeito de cada custo sobre essa diferença.

### Escalonamento e granularidade

O escalonamento `static` atribui as iterações antecipadamente. Se algumas partículas exigirem travessias mais longas, as outras threads podem esperar na barreira.
Com `dynamic,16`, cada thread solicita outro bloco de 16 partículas ao terminar o anterior. Essa distribuição pode reduzir a espera, mas cada solicitação tem custo.
Com `guided,64`, os blocos começam maiores e diminuem até o mínimo de 64 partículas, salvo o último bloco.
Para 100.000 partículas e 16 threads, o tempo médio caiu de 11,00 s com `static` para 9,71 s com `dynamic,16`.
As medições registram o tempo total. Atribuir essa diferença ao balanceamento exigiria medir o tempo de espera por thread.

**Limitações.**

- A construção da árvore é sequencial e ela passa a pesar mais conforme o cálculo das forças acelera. Paralelizá-la (ou reaproveitá-la entre os passos) seria o próximo passo para melhorar o ganho.
- O custo por partícula depende de como elas estão distribuídas, então o balanceamento pode mudar de entrada para entrada. O melhor escalonamento observado não necessariamente será o melhor para outras entradas.
- A árvore é feita de nós alocados individualmente e acessados por ponteiros, o que tende a causar cache miss. Isso pode limitar o ganho com mais threads, mas ainda não medimos.
- Em entradas pequenas, o custo de distribuir iterações e sincronizar a equipe pode reduzir o ganho. Para 1.000 partículas, 16 threads tiveram tempo médio maior que 8 threads nos três escalonamentos.
- O programa herda limitações do código original: o "rebote" nas bordas só trata deslocamentos pequenos por passo, e partículas em posições idênticas fazem a árvore crescer sem fim. Na nossa versão há um limite de profundidade (64) que aborta o programa nesse caso, em vez de ficar em loop.

## 8. Contribuição de cada integrante

As contribuições individuais aguardam confirmação dos integrantes.

| Participante | Parte |
|---|---|
| Arthur Tupynambá | Organização e revisão do relatório, incluindo metodologia e apresentação dos resultados. |
| Felipe Sakuma | Execução dos benchmarks, análise de desempenho, gráficos e discussão da lei de Amdahl. |
| Gabriel Coelho | Organização do repositório, implementação OpenMP e ferramentas de compilação e validação. |
| Rodrigo Rampazzo | Análise do problema, estudo de Barnes-Hut e preparação da explicação para a arguição. |

## 9. Uso de LLM

O grupo usou o OpenAI Codex para analisar o código sequencial, implementar a versão OpenMP e preparar os scripts de validação e medição.
A ferramenta também auxiliou na redação do relatório e na revisão dos conceitos de desempenho. O registro identifica os modelos conhecidos e os prompts usados. [Registro de uso de LLM](docs/llm-usage.md)

## Referências

- Código original do problema: <https://github.com/hpc-fci-mackenzie/mpp> (pasta `19`, `galaxy.zip`)
- Barnes, J.; Hut, P. *A hierarchical O(N log N) force-calculation algorithm*. Nature 324, 446–449, 1986.
