# Registro da execução validada

Execução completa realizada antes da entrega do código. Os valores abaixo vêm dos arquivos CSV desta execução; tempos não são universais. A validação em sua máquina e no GitHub Actions ainda não foi realizada.

## Solução manufaturada

| n | h | Erro infinito | Ordem | κ₂(A) |
|---:|---:|---:|---:|---:|
| 7 | 0.12500000 | 1.29507467e-02 | — | 25.2741 |
| 15 | 0.06250000 | 3.21896444e-03 | 2.008367 | 103.0869 |
| 31 | 0.03125000 | 8.03577679e-04 | 2.002087 | 414.3451 |
| 63 | 0.01562500 | 2.00821810e-04 | 2.000522 | 1659.3796 |
| 127 | 0.00781250 | 5.02009159e-05 | 2.000130 | 6639.5184 |

## Métodos em n=63

| Método | Iterações | Tempo mediano (s) | Resíduo relativo |
|---|---:|---:|---:|
| Direto esparso | — | 0.007149 | 4.4213e-13 |
| Jacobi | 15284 | 0.857060 | 9.9934e-09 |
| Gauss-Seidel | 7930 | 1.504715 | 9.9886e-09 |
| SOR | 259 | 0.055218 | 9.5327e-09 |

## Cenários em n=127, P0=15 W e Tlim=85 °C

| Cenário | Tmax (°C) | Potência-limite por bissecção (W) | Máximos empatados (mm) |
|---|---:|---:|---|
| uniforme | 57.269039 | 39.087294 | (10.000000, 10.000000) |
| central | 107.981774 | 9.929132 | (10.000000, 10.000000) |
| periferico | 93.539863 | 12.607429 | (4.531250, 10.000000) |
| dois_separados | 79.934950 | 16.902488 | (6.875000, 10.000000); (13.125000, 10.000000) |
| dois_proximos | 99.820778 | 11.283705 | (10.000000, 10.000000) |

12 testes passaram; 12 CSVs, 1 NPZ, 1 JSON de configuração e 11 PNGs gerados. Os parâmetros representam cenários idealizados. Consulte metodologia.md e referencias.md para interpretar as grandezas.
