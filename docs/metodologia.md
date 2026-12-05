# Metodologia e rastreabilidade do projeto

## A — Modelo e discretização

O modelo estacionário é −k ΔT = q, em um quadrado de lado L, com T = Tc nas quatro bordas, k constante e q em W/m³ no modelo dimensional. Assume-se temperatura uniforme ao longo da espessura d. A geometria não inclui transferência vertical. Com θ = T − Tc, as bordas tornam-se homogêneas; diferenças centrais fornecem

`4 θ[i,j] − θ[i-1,j] − θ[i+1,j] − θ[i,j-1] − θ[i,j+1] = h² q[i,j]/k`.

São n nós interiores por direção, h=L/(n+1), N=n² incógnitas e n+2 nós totais por direção. O vetor usa linhas da grade (y) e colunas (x), em ordem C. A matriz A=I⊗B+B⊗I, B=tridiag(−1,2,−1), é construída em CSR; a forma escalada Aθ=b evita confundir o resíduo do sistema discreto com o resíduo da EDP. O número de não nulos é 5n²−4n. O campo completo é recuperado adicionando Tc. O estêncil segue Wick (2019), seção 6.8; o uso de resolução espacial para estudar temperatura é motivado por Huang et al. (2006), seção II-B, sem reproduzir integralmente o HotSpot.

## B — Verificação por solução manufaturada

No quadrado unitário adimensional, k=1 e Tc=0, toma-se T=sin(πx)sin(πy), logo q=2π²T. O erro máximo é max_i |T_h,i−T_exata,i|. Calcula-se a ordem p=log(E_h/E_h/2)/log(2) nas malhas n=7,15,31,63,127; usa-se referência direta esparsa, verificada por resíduo, e valida-se a ordem em [1,95;2,1]. A solução manufaturada verifica a implementação numérica, não a validade física do chip. Fundamentação: Salari e Knupp (2000); Wick (2019).

## C — Métodos lineares e tolerâncias

Aulas de Sistemas Lineares (slides 22–31) e Normas Vetoriais do professor; Justo et al. (2020), seções 4.6 e 4.7. Jacobi usa exclusivamente valores antigos. Gauss-Seidel usa os valores atualizados; a ordenação xadrez (red-black) é uma permutação de Gauss-Seidel: em um estêncil de cinco pontos não há vizinhos da mesma cor, portanto atualizações de cada cor são independentes. SOR usa θ_novo=(1−ω)θ_antigo+ωθ_GS, com ω=2/[1+sin(π/(n+1))], para o operador quadrado de Poisson. Essa escolha vem da teoria espectral, não de ajuste aos resultados. Para os três iterativos, a aproximação inicial é zero e cada iteração é uma varredura completa (duas cores no GS/SOR).

Parada comum: simultaneamente `||b−Aθ||∞/||b||∞ <= tol` e `||θ_novo−θ_antigo||∞/||θ_novo||∞ <= tol`. Vetor b nulo tem solução imediata. Usam-se tol=10⁻⁸, limite de 100.000 iterações e float64. O resíduo absoluto do sistema escalado também é registrado. Erro algébrico = norma infinita da diferença em relação à solução direta na mesma malha. Erro total = diferença em relação à função manufaturada. Direto denso (`numpy.linalg.solve`) até n=31; referência esparsa (`scipy.sparse.linalg.spsolve`) em todas as malhas. Os diretos não têm contagem de iterações (zero é código para não aplicável). Seus resultados são verificados por resíduo relativo <= 10⁻⁸, não por critério de parada iterativo. A matriz é montada antes dos cronômetros; o tempo denso inclui conversão CSR→denso, o tempo esparso inclui a fatoração, o tempo iterativo inclui as iterações, cálculo das métricas e histórico. Mediana de três repetições, BLAS limitado a uma thread. Não se afirma superioridade universal de tempo; GS pode executar menos iterações e ainda ser mais lento que Jacobi devido à implementação em duas cores. A referência esparsa é uma extensão justificada pelo crescimento de N.

Comparação em n=7,15,31,63 com solução manufaturada; teste adicional de todos os métodos no mapa central n=31. Para tol=10⁻²,10⁻⁴,10⁻⁶,10⁻⁸,10⁻¹⁰ em n=31 registra-se erro algébrico, erro total, resíduo, iterações e tempo. O erro total pode diminuir ou aumentar ligeiramente por cancelamento entre erro espacial e algébrico; seu patamar não indica falha do método.

## D — Condicionamento e convergência

Os autovalores de A são 4−2cos(pπ/(n+1))−2cos(qπ/(n+1)), para p,q=1,...,n. Todos são positivos, logo a matriz é simétrica definida positiva. κ₂(A)=λ_max/λ_min=cot²(π/(2(n+1))), invariante à escala k/h². A razão espectral é exata para esta geometria; a SVD densa é usada como checagem em n=7,15. O critério suficiente das linhas é igual a 1 nas malhas com pontos interiores de quatro vizinhos e, portanto, inconclusivo, não uma prova de divergência. A convergência de Jacobi segue ρ_J=cos(π/(n+1))<1; GS em ordenação xadrez tem ρ_GS=ρ_J² e SOR para o ω escolhido tem ρ_SOR=ω−1<1. A ordem xadrez é uma ordenação consistente do operador bipartido. As propriedades espectrais podem ser deduzidas da base de senos; ver Wick (2019), seção 6.8, e Li, Z. (notas MA580), seção 4.6, distinta da revisão térmica de Li et al. (2024).

## E — Cenários térmicos e potência-limite

| Parâmetro | Valor | Justificativa |
|---|---:|---|
| L | 20 mm | Dimensão de exemplo de die em Huang et al. (2006), seção II-B. |
| d | 0,5 mm | Hipótese de simulação de placa fina. |
| k | 130 W/(m K) | Condutividade constante escolhida para cenário ilustrativo de material semelhante ao silício; não é dado medido nem parâmetro de GPU comercial. |
| Tc | 40 °C | Contorno lateral isotérmico assumido; não equivale à temperatura ambiente de data center. |
| Tlim | 85 °C | Limite hipotético de comparação, não especificação operacional. |
| P0 | 15 W | Potência de referência da placa idealizada, não TDP de uma GPU. |
| σ | 0,08 L = 1,6 mm | Largura das fontes gaussianas, escolhida para o experimento. |

Cenários: fonte uniforme, gaussiana central (0,5;0,5), periférica (0,2;0,5), duas separadas (0,3;0,5) e (0,7;0,5), duas próximas (0,42;0,5) e (0,58;0,5). Coordenadas são frações de L. Nos casos duplos cada gaussiana recebe 50% de P0. A normalização nodal interior garante Σ q_ij h² d=P0 exatamente em cada malha; no refinamento altera-se ligeiramente a amplitude amostrada, especialmente no caso uniforme, devido à quadratura que exclui nós de fronteira. Não se afirma segunda ordem para os máximos dos mapas físicos; a segunda ordem foi verificada exclusivamente na solução manufaturada. Refinamento térmico usa n=31,63,127,255. Mapas e busca de potência usam n=127 (h=0,15625 mm); n=255 serve como comparação de sensibilidade. Os picos são máximos nodais, não máximos contínuos exatos; empates em até 10⁻⁹ °C são registrados. O balanço discreto P0=k d Σ θ_nós_adj_borda verifica a conservação de energia do sistema discretizado, não é validação experimental do modelo físico.

Para α>=0, qα=αq0; resolve-se o sistema a cada avaliação de g(α)=Tmax(α)−Tlim, reutilizando fatoração esparsa. Fase I: a=0, b=1, duplica-se b até haver mudança de sinal ou zero. Fase II: bissecção e secante (implementações próprias), tolerâncias simultâneas de 10⁻⁹ na escala α e 10⁻⁷ °C no resíduo, ou zero exato, max_iter=200. Como A e k são fixos e as fontes não negativas, θ(α)=α θ(1), então g é afim e α_ref=(Tlim−Tc)/max θ(1). Isso explica a convergência da secante em 1–2 passos e fornece conferência independente, sem substituir a execução dos métodos. A quantidade P_lim=α P0 é um limite estimado para o cenário idealizado, não uma recomendação de operação real. O valor arredondado ou aproximado não constitui margem de segurança. Fundamentos de zeros: aula do professor de 21/08/2026 e REAMAT. Motivação térmica: Huang et al. (2006), Skadron et al. (2004), Li et al. (2024), Lin et al. (2024).

## Figuras geradas e questões para a discussão futura

| Figura | Interpretação a desenvolver no artigo |
|---|---|
| 01 | Verificação da segunda ordem no domínio unitário. |
| 02 | Aumento de κ₂ com n²; conferência por SVD. |
| 03 | Comparação da quantidade de varreduras para a mesma tolerância. |
| 04 | Comparação de tempos medidos, incluindo solução direta esparsa; não confundir iterações com tempo. |
| 05 | Decaimento de resíduos em n=31 e efeito da relaxação. |
| 06 | Redução do erro algébrico e patamar imposto pela discretização. |
| 07 | Mapas de fonte com escala comum e mesma potência total. |
| 08 | Mapas de temperatura com escala comum e máximos destacados. |
| 09 | Sensibilidade da temperatura máxima à malha e à normalização nodal. |
| 10 | Relação afim entre potência e Tmax, cruzamentos com o limite hipotético. |
| 11 | Comparação da potência-limite entre distribuições. |

A comparação é controlada: a distribuição espacial varia mantendo P0, k, L, d e Tc fixos. A comparação de tempo é condicionada à implementação e à máquina. O relatório deve discutir limitações (sem validação com sensores ou simulador industrial, sem transientes, sem dependência térmica de k, sem encapsulamento, sem throttling real), sem afirmar que o estudo reproduz o HotSpot ou prevê uma GPU comercial. As figuras são de elaboração própria, derivadas dos CSV e NPZ, não reproduzidas de artigos. No template do professor, inserir título, numeração e fonte em cada figura; manter referências autor-data com abntex2cite e o link real do repositório no apêndice.
