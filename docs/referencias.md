# Auditoria das referências bibliográficas

Consulta realizada em 4 de dezembro de 2026, antes da implementação. As cinco referências da proposta foram identificadas e consultadas nas seções pertinentes ao estudo. O acesso à edição HTML original do REAMAT e ao texto na plataforma ScienceDirect apresentou restrições; as respectivas cópias de texto/PDF foram localizadas em fontes alternativas. Não são dados experimentais do presente trabalho. Para o relatório, cite as publicações originais, com os DOI abaixo, e não confunda a revisão de Li et al. (2024) com as notas matemáticas de Zhilin Li.

## Referências da proposta

### Huang et al. (2006)
HUANG, W.; GHOSH, S.; VELUSAMY, S.; SANKARANARAYANAN, K.; SKADRON, K.; STAN, M. R. HotSpot: a compact thermal modeling methodology for early-stage VLSI design. *IEEE Transactions on Very Large Scale Integration (VLSI) Systems*, v. 14, n. 5, p. 501–513, 2006. DOI: [10.1109/TVLSI.2006.876103](https://doi.org/10.1109/TVLSI.2006.876103).

- Texto consultável: [PDF da University of Virginia](https://www.cs.virginia.edu/~skadron/Papers/hotspot_tvlsi06.pdf).
- Seções I, II-A, II-B e V: modelos compactos de temperatura, representação espacial, relação entre densidade da grade, precisão e custo. Na p. 506, o trabalho discute um die de 20 mm × 20 mm; adotamos essa dimensão como inspiração, não os demais parâmetros do exemplo. O HotSpot representa múltiplas camadas e dinâmica térmica; nosso modelo de Poisson estacionário 2D é uma simplificação independente.

### Li et al. (2024)
LI, Z.; LUO, H.; JIANG, Y.; LIU, H.; XU, L.; CAO, K.; WU, H.; GAO, P.; LIU, H. Comprehensive review and future prospects on chip-scale thermal management: core of data center's thermal management. *Applied Thermal Engineering*, v. 251, art. 123612, 2024. DOI: [10.1016/j.applthermaleng.2024.123612](https://doi.org/10.1016/j.applthermaleng.2024.123612).

- Metadados da [editora](https://www.sciencedirect.com/science/article/pii/S1359431124012808) confirmados; o acesso integral direto pela editora foi bloqueado neste ambiente. Foi consultada uma [reprodução textual do artigo](https://www.scribd.com/document/1024775676/2024-Comprehensive-Review-and-Future-Prospects-on-Chip-scale-Thermal-Management-core-of-Data-Center-Thermal-Management), que contém o corpo, conclusão e referências. Recomenda-se conferir o PDF editorial via acesso institucional UNIFESP antes da redação definitiva, sobretudo se forem necessários dados quantitativos ou figuras do artigo. Não utilizamos valores quantitativos desta reprodução no código.
- Seções 2.1–2.2 e 5: papel da concentração de potência, mecanismos de condução/convecção e motivação de resfriamento em escala de chip. Usar na introdução e na discussão de limitações, não como fonte dos parâmetros hipotéticos.

### Lin et al. (2024)
LIN, J.; LIN, W.; HUANG, H.; LIN, W.; LI, K. Thermal modeling and thermal-aware energy saving methods for cloud data centers: a review. *IEEE Transactions on Sustainable Computing*, v. 9, n. 3, p. 571–590, 2024. DOI: [10.1109/TSUSC.2023.3346332](https://doi.org/10.1109/TSUSC.2023.3346332). O ano de publicação no volume é 2024, mesmo com 2023 no DOI.

- Texto: [PDF em página acadêmica de Keqin Li](https://cs.newpaltz.edu/~lik/publications/Jianpeng-Lin-IEEE-TSUSC-2024).
- Seções I, II, III e VI: relação entre modelagem, restrições térmicas e gerenciamento de sistemas de resfriamento. Diferencia escalas de chip, servidor, rack e sala; não confundir a temperatura de entrada de um servidor com a temperatura do chip ou com nosso contorno lateral. Fundamenta a relevância do estudo no nível de data centers, não uma estimativa direta de economia energética.

### Skadron et al. (2004)
SKADRON, K.; STAN, M. R.; SANKARANARAYANAN, K.; HUANG, W.; VELUSAMY, S.; TARJAN, D. Temperature-aware microarchitecture: modeling and implementation. *ACM Transactions on Architecture and Code Optimization*, v. 1, n. 1, p. 94–125, 2004. DOI: [10.1145/980152.980157](https://doi.org/10.1145/980152.980157).

- Texto: [PDF da University of Virginia](https://www.cs.virginia.edu/~skadron/Papers/thermal_taco04.pdf).
- Introdução e seção de modelagem: temperatura depende da distribuição espacial de potência e da difusão lateral; o modelo térmico auxilia decisões de gerenciamento térmico dinâmico. Fundamenta a comparação de mapas com mesma potência total em posições diferentes. Nosso modelo não simula DVFS, sensores ou throttling.

### Justo et al. (2020)
JUSTO, D. A. R.; SAUTER, E.; AZEVEDO, F. S.; GUIDI, L. F.; KONZEN, P. H. A. (org.). *Cálculo numérico: um livro colaborativo*. Versão Python. REAMAT/UFRGS, 19 ago. 2020.

- [Repositório oficial](https://github.com/reamat/CalculoNumerico), [endereço original da edição online](https://www.ufrgs.br/reamat/CalculoNumerico/livro-py/main.html), [PDF consultado, versão de 19/08/2020](https://educacao.areado.mg.gov.br/?jet_download=13394a5210457b38b2d9aa4c8acb7ca2ef3e102c).
- A versão consultada identifica os organizadores e fornece capítulos sobre zeros, sistemas, condicionamento e métodos iterativos (seções 4.6–4.7). As implementações do projeto foram escritas para o estêncil de Poisson, não copiadas do livro. Para a EDP 2D e a solução manufaturada, usamos as referências adicionais abaixo.

## Complementos matemáticos verificados

- WICK, T. *Numerical Methods for Partial Differential Equations*. Hannover: Leibniz Universität Hannover, 28 nov. 2019. Notas de aula, seção 6.8, p. 76–78. [PDF](https://www.thomaswick.org/links/lecture_notes_Numerics_PDEs_Nov_28_2019.pdf). Estêncil de cinco pontos, positividade, ordem espacial e autovalores do operador. A fórmula exata de κ₂ usada no código é deduzida da razão dos autovalores, sem depender de aproximações assintóticas.
- SALARI, K.; KNUPP, P. *Code verification by the method of manufactured solutions*. Albuquerque: Sandia National Laboratories, 2000. Relatório SAND2000-1444. [Registro institucional](https://www.sandia.gov/research/publications/details/code-verification-by-the-method-of-manufactured-solutions-2000-06-01/). [Registro e cópia institucional na UNT](https://digital.library.unt.edu/ark:/67531/metadc702130/). Fundamenta a verificação da ordem de convergência; não equivale a validação experimental.
- LI, Zhilin. *MA580: Numerical Analysis I*. North Carolina State University, notas de aula, seção 4.6, s.d. [PDF](https://zhilin.math.ncsu.edu/TEACHING/MA402_Summer/ma580_book.pdf). Autovalores do problema discreto de Poisson e parâmetro de relaxação ótimo teórico.

## Materiais do professor (fornecidos no chat)

- SALLES NETO, L. L. *Resolução de sistemas lineares*. ICT/UNIFESP, 2026. Slides 5 e 20–31: métodos diretos, Jacobi, Gauss-Seidel, critérios suficientes de convergência e custo.
- SALLES NETO, L. L. *Normas vetoriais*. ICT/UNIFESP, 28 ago. 2026. Normas infinita e euclidiana, distinção de resíduo e erro, erro relativo.
- SALLES NETO, L. L. *Zeros de funções: métodos da bissecção, de Newton-Raphson e da secante*. ICT/UNIFESP, 21 ago. 2026. Slides 3, 6–8 e 12–17: isolamento, refinamento, critérios de parada, contagem de avaliações.

Os slides de interpolação, ajuste de curvas, integração e sistemas não lineares foram disponibilizados na conversa, mas não são necessários ao núcleo do projeto estacionário linear; não serão citados apenas para aumentar a bibliografia. Os artigos não são redistribuídos no repositório.
