# Mapas térmicos de GPUs e aceleradores de IA

Projeto final de Cálculo Numérico — ICT/UNIFESP. Professor Luiz Leduino de Salles Neto.

## Objetivo

Estudar a distribuição estacionária de temperatura em um modelo bidimensional de chip, por diferenças finitas, comparando erro espacial, condicionamento, métodos lineares e custo computacional. A potência-limite é estimada por busca de zeros para diferentes distribuições espaciais de potência.

O modelo é **didático e idealizado**, não representa uma GPU comercial específica. Não deve ser utilizado como limite operacional de hardware. A dissipação ocorre apenas por contornos laterais isotérmicos, sem representar encapsulamento, convecção, resistência de interface, resfriamento vertical ou realimentação da potência com a temperatura.

## Como executar

Requer Python 3.12 ou superior (validado inicialmente em Python 3.13). No terminal PowerShell do VS Code, dentro da pasta do projeto:

```powershell
python --version
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe executar.py
```

O último comando executa os testes automatizados, todos os experimentos e a geração dos gráficos. Não é necessário ativar a venv nem executar os arquivos individualmente. Se houver mais de uma instalação de Python, pode-se substituir `python` pela instalação desejada ao criar a venv.

Para executar somente os testes:

```powershell
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
```

Para gerar novamente os gráficos usando os dados já existentes:

```powershell
.\.venv\Scripts\python.exe graficos.py
```

Para preservar os resultados desta primeira execução e gerar novos resultados em outra pasta:

```powershell
.\.venv\Scripts\python.exe executar.py --saida resultados_local
```

Em Linux/macOS, substitua `.\.venv\Scripts\python.exe` por `./.venv/bin/python`.

## Organização

| Arquivo | Finalidade |
|---|---|
| `modelo.py` | Malha, matriz esparsa, fonte, condições de contorno e parâmetros térmicos. |
| `metodos.py` | Jacobi, Gauss-Seidel, SOR, solução direta, bissecção e secante. |
| `experimentos.py` | Experimentos dos eixos A–E e registro dos resultados. |
| `graficos.py` | Geração de figuras a partir dos resultados registrados. |
| `executar.py` | Ponto de entrada para executar todo o projeto. |
| `tests/test_modelo.py` | Testes numéricos automatizados. |
| `docs/metodologia.md` | Derivação, configuração, métricas, hipóteses e limitações. |
| `docs/referencias.md` | Auditoria bibliográfica e relação entre fontes e implementação. |
| `docs/referencias.bib` | Metadados bibliográficos para o futuro artigo. |
| `resultados/` | Resultados da execução de validação: CSV, configuração, campos térmicos e PNGs. |
| `execucao_validacao.log` | Saída real da execução inicial completa (última revisão). |
| `.github/workflows/testes.yml` | Execução automatizada do projeto no GitHub Actions, após publicação. |

## Resultados e reprodução

Os CSVs preservam a precisão computacional; o arredondamento para publicação deve ser feito somente na apresentação. `resultados/configuracao.json` registra parâmetros, malhas, ambiente e bibliotecas. Tempos são medianas de três execuções dos solvers lineares, limitando as bibliotecas BLAS a uma thread; podem mudar com hardware, versão e carga do sistema. A contagem dos métodos de zeros é referente ao refinamento, não inclui a fase de isolamento nem a verificação final. A referência nas malhas grandes é a solução direta esparsa, enquanto `numpy.linalg.solve` é usado nas pequenas. Os métodos iterativos são implementados, sem chamar solvers iterativos prontos.

As figuras em `resultados/figuras/` foram geradas automaticamente e podem ser inseridas no artigo. Ver `docs/metodologia.md` para associá-las aos objetivos e interpretar as métricas. A execução do GitHub Actions ainda depende do envio do repositório ao GitHub.
