"""Gera figuras a partir dos dados registrados, sem refazer os experimentos."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from modelo import CENARIOS

ROTULOS = {"uniforme": "Uniforme", "central": "Hotspot central",
           "periferico": "Hotspot periférico", "dois_separados": "Dois separados",
           "dois_proximos": "Dois próximos"}


def ler(pasta, nome):
    with (pasta / nome).open(encoding="utf-8", newline="") as arquivo:
        return list(csv.DictReader(arquivo))


def valores(linhas, chave):
    return np.array([float(linha[chave]) for linha in linhas])


def finalizar(figura, pasta, nome):
    figura.savefig(pasta / f"{nome}.png", dpi=220, bbox_inches="tight")
    plt.close(figura)


def curva(figura, eixo, xlabel, ylabel):
    eixo.set_xlabel(xlabel)
    eixo.set_ylabel(ylabel)
    eixo.grid(True, which="major", alpha=.3)
    figura.tight_layout()


def gerar_graficos(pasta):
    pasta = Path(pasta)
    destino = pasta / "figuras"
    destino.mkdir(exist_ok=True)
    plt.rcParams.update({"font.size": 11, "axes.spines.top": False,
                         "axes.spines.right": False, "figure.dpi": 120})
    dados = ler(pasta, "validacao_manufaturada.csv")
    h, erro = valores(dados, "h"), valores(dados, "erro_inf")
    fig, ax = plt.subplots(figsize=(7, 4.3))
    ax.loglog(h, erro, "o-", label="Erro observado")
    ax.loglog(h, erro[0]*(h/h[0])**2, "--", label="Referência $O(h^2)$")
    ax.legend()
    curva(fig, ax, "Passo espacial h", "Erro máximo absoluto")
    finalizar(fig, destino, "01_ordem_espacial")

    dados = ler(pasta, "condicionamento.csv")
    n, kappa = valores(dados, "incognitas"), valores(dados, "kappa_2_espectral")
    fig, ax = plt.subplots(figsize=(7, 4.3))
    ax.loglog(n, kappa, "o-", label="Razão espectral exata")
    pequenos = [d for d in dados if d["kappa_2_svd"]]
    ax.loglog(valores(pequenos, "incognitas"), valores(pequenos, "kappa_2_svd"),
              "x", markersize=10, label="SVD densa")
    ax.legend()
    curva(fig, ax, "Número de incógnitas $N=n^2$", "Número de condição $\\kappa_2(A)$")
    finalizar(fig, destino, "02_condicionamento")

    dados = ler(pasta, "comparacao_metodos.csv")
    for campo, nome, unidade, incluir_diretos in (
            ("iteracoes", "03_iteracoes_malha", "Iterações", False),
            ("tempo_mediano_s", "04_tempo_malha", "Tempo mediano (s)", True)):
        fig, ax = plt.subplots(figsize=(7, 4.3))
        for metodo in dict.fromkeys(d["metodo"] for d in dados):
            if not incluir_diretos and metodo.startswith("Direto"):
                continue
            subset = [d for d in dados if d["metodo"] == metodo]
            ax.loglog(valores(subset, "incognitas"), valores(subset, campo), "o-", label=metodo)
        ax.legend(fontsize=9)
        curva(fig, ax, "Número de incógnitas $N=n^2$", unidade)
        finalizar(fig, destino, nome)

    dados = ler(pasta, "historico_convergencia.csv")
    fig, ax = plt.subplots(figsize=(7, 4.3))
    for metodo in dict.fromkeys(d["metodo"] for d in dados):
        subset = [d for d in dados if d["metodo"] == metodo]
        ax.semilogy(valores(subset, "iteracao"), valores(subset, "residuo_relativo_inf"), label=metodo)
    ax.axhline(1e-8, linestyle=":", color="gray", label="Tolerância")
    ax.legend()
    curva(fig, ax, "Iteração completa (n = 31)", "Resíduo relativo em norma infinita")
    finalizar(fig, destino, "05_convergencia")

    dados = ler(pasta, "tolerancias.csv")
    fig, ax = plt.subplots(figsize=(7, 4.3))
    # O mesmo conjunto de tolerâncias para os três métodos.
    for metodo in dict.fromkeys(d["metodo"] for d in dados):
        subset = [d for d in dados if d["metodo"] == metodo]
        ax.loglog(valores(subset, "tolerancia"), valores(subset, "erro_algebrico_inf"), "o-", label=metodo+" (algébrico)")
        ax.loglog(valores(subset, "tolerancia"), valores(subset, "erro_exato_inf"), "x--", label=metodo+" (total)")
    ax.legend(fontsize=8, ncol=2)
    curva(fig, ax, "Tolerância relativa", "Erro em norma infinita")
    finalizar(fig, destino, "06_tolerancia_erro")

    config = json.loads((pasta / "configuracao.json").read_text(encoding="utf-8"))
    lado = config["parametros_termicos"]["lado"]*1000
    campos = np.load(pasta / "campos_termicos.npz")
    # Escalas de cor compartilhadas permitem comparar quantitativamente os cenários.
    for prefixo, nome, rotulo in (("q", "07_mapas_potencia", "Densidade de potência (W/mm³)"),
                                  ("T", "08_mapas_temperatura", "Temperatura (°C)")):
        minimo = 0 if prefixo == "q" else config["parametros_termicos"]["contorno"]
        maximo = max(float(campos[f"{prefixo}_{c}"].max()) for c in CENARIOS)
        fig, axes = plt.subplots(2, 3, figsize=(10, 6.3), layout="constrained")
        for ax, cenario in zip(axes.flat, CENARIOS):
            campo = campos[f"{prefixo}_{cenario}"]
            eixo = (np.linspace(0, lado, campo.shape[0]) if prefixo == "T" else
                    np.linspace(0, lado, campo.shape[0]+2)[1:-1])
            imagem = ax.pcolormesh(eixo, eixo, campo, shading="nearest", cmap="inferno",
                                   vmin=minimo, vmax=maximo)
            if prefixo == "T":
                iy, ix = np.where(np.isclose(campo, campo.max(), atol=1e-9, rtol=0))
                ax.plot(eixo[ix], eixo[iy], linestyle="none", marker="+",
                        color="cyan", markersize=9)
            ax.set(title=ROTULOS[cenario], xlim=(0, lado), ylim=(0, lado), aspect="equal",
                   xlabel="x (mm)", ylabel="y (mm)")
        axes.flat[-1].axis("off")
        fig.colorbar(imagem, ax=list(axes.flat), shrink=.85, label=rotulo)
        finalizar(fig, destino, nome)
    campos.close()

    dados = ler(pasta, "refinamento_termico.csv")
    fig, ax = plt.subplots(figsize=(7, 4.3))
    for cenario in CENARIOS:
        subset = [d for d in dados if d["cenario"] == cenario]
        ax.semilogx(valores(subset, "h_mm"), valores(subset, "temperatura_max_C"), "o-", label=ROTULOS[cenario])
    ax.legend(fontsize=9)
    curva(fig, ax, "Passo espacial (mm)", "Temperatura máxima (°C)")
    finalizar(fig, destino, "09_refinamento_termico")

    dados = ler(pasta, "curvas_potencia.csv")
    fig, ax = plt.subplots(figsize=(7, 4.6))
    for cenario in CENARIOS:
        subset = [d for d in dados if d["cenario"] == cenario]
        ax.plot(valores(subset, "potencia_W"), valores(subset, "temperatura_max_C"), label=ROTULOS[cenario])
    ax.axhline(config["parametros_termicos"]["limite"], color="gray", linestyle="--", label="Limite do cenário")
    ax.legend(fontsize=9)
    curva(fig, ax, "Potência total dissipada (W)", "Temperatura máxima (°C)")
    finalizar(fig, destino, "10_potencia_temperatura")

    dados = [d for d in ler(pasta, "potencia_limite.csv") if d["metodo"] == "Bissecção"]
    fig, ax = plt.subplots(figsize=(7, 4.3))
    barras = ax.barh([ROTULOS[d["cenario"]] for d in dados], valores(dados, "potencia_limite_W"))
    ax.bar_label(barras, fmt="%.2f", padding=4)
    ax.set_xlim(0, 1.15*max(valores(dados, "potencia_limite_W")))
    ax.invert_yaxis()
    curva(fig, ax, "Potência-limite estimada (W)", "Distribuição de potência")
    finalizar(fig, destino, "11_potencia_limite")
    print(f"11 figuras geradas em {destino}", flush=True)


if __name__ == "__main__":
    gerar_graficos(Path(__file__).resolve().parent / "resultados")
