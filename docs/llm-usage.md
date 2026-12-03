# Uso de LLM

O grupo utilizou o OpenAI Codex para analisar o código, planejar a paralelização, implementar a versão OpenMP e apoiar a validação e a medição. A ferramenta também auxiliou na elaboração do relatório e no resumo dos slides.

Na implementação inicial, foi usada a família GPT-6. O modelo exato dessa etapa não foi registrado. A revisão do relatório com os slides utilizou `gpt-6.1-terra`.

## Prompts relacionados ao trabalho

> Considere que meu grupo é o tema: galaxy simulator
>
> Analise tudo isso que tem acima e o que tem na pasta que estamos e veja o que precisa ser feito inicialmente. Já estruture certinho tudo que você irá fazer pois você irá estruturar o projeto inteiro. Ainda não code nada.

> use subagentes e resuma os slides em um markdown

> Okeyu, use a descrição do trabalho e o resumo dos slides para melhorar nosso readme.md.

> vamos refazer a execução na minha máquina. atualizar o ambiente de testes e fazer os todos

> Agora, review readme.md. Quero que seja coerente com os slides e traga discussões mencionadas nos slides, como speedup teórico e essas coisas. Também verifique informações meta de conversa com agentes de ia, e tambem detalhes de execução inúteis como máquina desligou no meio da execução.
