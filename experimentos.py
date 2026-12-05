"""Experimentos reproduzíveis para os eixos A–E da proposta."""
import csv
import json
import platform
import sys
from dataclasses import asdict
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
import scipy
from scipy.sparse.linalg import factorized
from threadpoolctl import threadpool_info, threadpool_limits

from metodos import (bisseccao, norma_inf, resolver_direto,
                     resolver_iterativo, secante)
from modelo import (CENARIOS, Malha, ParametrosTermicos, fluxo_contorno,
                    mapa_potencia, potencia_dissipada, solucao_manufaturada)

MALHAS = (7, 15, 31, 63, 127)
MALHAS_COMPARACAO = (7, 15, 31, 63)
METODOS = ("Jacobi", "Gauss-Seidel", "SOR")
TOLERANCIA = 1e-8
MAX_ITER = 100_000
REPETICOES = 3


def salvar_csv(pasta, nome, linhas):
    if not linhas:
        raise ValueError(f"Tabela vazia: {nome}")
    with (pasta / nome).open("w", newline="", encoding="utf-8") as arquivo:
        escritor = csv.DictWriter(arquivo, fieldnames=list(linhas[0]))
        escritor.writeheader()
        escritor.writerows(linhas)


def resumo_metodo(nome, malha, resultado, referencia, exata=None, tol=TOLERANCIA):
    return {"n": malha.n, "incognitas": malha.n**2, "metodo": nome,
            "tolerancia": tol, "iteracoes": resultado.iteracoes,
            "tempo_mediano_s": resultado.segundos,
            "residuo_inf": resultado.residuo,
            "residuo_relativo_inf": resultado.residuo_relativo,
            "passo_relativo_inf": resultado.passo_relativo,
            "erro_algebrico_inf": norma_inf(resultado.solucao-referencia),
            "erro_exato_inf": (norma_inf(resultado.solucao-exata)
                               if exata is not None else ""),
            "convergiu": resultado.convergiu}


def repetir(funcao):
    resultados = [funcao() for _ in range(REPETICOES)]
    resultado = resultados[-1]
    resultado.segundos = median(item.segundos for item in resultados)
    if not all(item.convergiu for item in resultados):
        raise RuntimeError("Um dos solvers não convergiu.")
    return resultado


def validar_e_comparar(pasta):
    erros, condicionamento, comparacao, historico = [], [], [], []
    anterior = None
    for n in MALHAS:
        malha = Malha(n)
        matriz = malha.matriz()
        exata, b = solucao_manufaturada(malha)
        ref = repetir(lambda: resolver_direto(matriz, b))
        erro = norma_inf(ref.solucao - exata)
        ordem = "" if anterior is None else np.log2(anterior/erro)
        erros.append({"n": n, "incognitas": n*n, "h": malha.h,
                      "erro_inf": erro, "ordem_observada": ordem,
                      "residuo_inf": ref.residuo,
                      "residuo_relativo_inf": ref.residuo_relativo})
        anterior = erro
        cond = malha.condicionamento()
        cond_denso = (np.linalg.cond(matriz.toarray(), p=2) if n <= 15 else "")
        if cond_denso != "":
            assert np.isclose(cond, cond_denso, rtol=1e-10)
        condicionamento.append({"n": n, "incognitas": n*n, "h": malha.h,
                                "kappa_2_espectral": cond,
                                "kappa_2_svd": cond_denso,
                                "rho_jacobi": malha.raio_jacobi(),
                                "rho_gauss_seidel": malha.raio_jacobi()**2,
                                "rho_sor_otimo": malha.omega_sor()-1,
                                "criterio_linhas": float(np.max((np.asarray(abs(matriz).sum(axis=1)).ravel()-4)/4)),
                                "omega_sor": malha.omega_sor(),
                                "nnz": matriz.nnz,
                                "memoria_densa_bytes": 8*n**4,
                                "memoria_csr_bytes": (matriz.data.nbytes +
                                                      matriz.indices.nbytes +
                                                      matriz.indptr.nbytes)})
        print(f"MMS n={n:3d}: erro={erro:.6e}; ordem={ordem}; kappa={cond:.3f}", flush=True)
        if n not in MALHAS_COMPARACAO:
            continue
        comparacao.append(resumo_metodo("Direto esparso", malha, ref, ref.solucao, exata))
        if n <= 31:
            direto = repetir(lambda: resolver_direto(matriz, b, denso=True))
            comparacao.append(resumo_metodo("Direto denso", malha, direto, ref.solucao, exata))
        for metodo in METODOS:
            resultado = repetir(lambda: resolver_iterativo(
                malha, b, metodo, TOLERANCIA, MAX_ITER, matriz=matriz))
            comparacao.append(resumo_metodo(metodo, malha, resultado, ref.solucao, exata))
            if n == 31:
                historico.extend({"metodo": metodo, "iteracao": k,
                                  "residuo_relativo_inf": r, "passo_relativo_inf": p}
                                 for k, r, p in resultado.historico)
            print(f"  {metodo}: {resultado.iteracoes} it.; {resultado.segundos:.4f} s", flush=True)
    assert all(1.95 < linha["ordem_observada"] < 2.1 for linha in erros[1:])
    salvar_csv(pasta, "validacao_manufaturada.csv", erros)
    salvar_csv(pasta, "condicionamento.csv", condicionamento)
    salvar_csv(pasta, "comparacao_metodos.csv", comparacao)
    salvar_csv(pasta, "historico_convergencia.csv", historico)


def estudar_tolerancia(pasta):
    malha = Malha(31)
    matriz = malha.matriz()
    exata, b = solucao_manufaturada(malha)
    ref = resolver_direto(matriz, b)
    linhas = []
    for tol in (1e-2, 1e-4, 1e-6, 1e-8, 1e-10):
        for metodo in METODOS:
            resultado = repetir(lambda: resolver_iterativo(
                malha, b, metodo, tol, MAX_ITER, matriz=matriz))
            linhas.append(resumo_metodo(metodo, malha, resultado,
                                       ref.solucao, exata, tol))
    salvar_csv(pasta, "tolerancias.csv", linhas)
    print("Estudo de tolerâncias concluído.", flush=True)


def estudar_hotspots(pasta, parametros):
    linhas, refinamento, comparacao = [], [], []
    mapa_fontes, mapa_temperaturas = {}, {}
    for n in (31, 63, 127, 255):
        malha = Malha(n, parametros.lado)
        matriz = malha.matriz()
        for cenario in CENARIOS:
            fonte = mapa_potencia(malha, parametros, cenario)
            b = malha.vetor_fonte(fonte, parametros.condutividade)
            resultado = resolver_direto(matriz, b)
            theta = resultado.solucao
            temperatura = malha.campo(theta, parametros.contorno)
            pos_y, pos_x = np.unravel_index(np.argmax(temperatura), temperatura.shape)
            # Máximos empatados por simetria, dentro da precisão numérica.
            posicoes = np.argwhere(np.isclose(temperatura, temperatura.max(),
                                             atol=1e-9, rtol=0))
            picos = "; ".join(f"({1000*ix*malha.h:.6f}, {1000*iy*malha.h:.6f})"
                              for iy, ix in posicoes)
            potencia = potencia_dissipada(malha, parametros, fonte)
            fluxo = fluxo_contorno(theta, malha, parametros)
            assert resultado.convergiu and np.isclose(potencia, fluxo, rtol=1e-8)
            assert temperatura.min() >= parametros.contorno - 1e-10
            refinamento.append({"n": n, "h_mm": 1000*malha.h, "cenario": cenario,
                                "temperatura_max_C": float(temperatura.max()),
                                "x_hotspot_mm": 1000*pos_x*malha.h,
                                "y_hotspot_mm": 1000*pos_y*malha.h,
                                "maximos_empatados_xy_mm": picos})
            if n == 127:
                linhas.append({"cenario": cenario, "n": n,
                               "potencia_W": potencia, "fluxo_contorno_W": fluxo,
                               "erro_balanco_W": abs(potencia-fluxo),
                               "temperatura_max_C": float(temperatura.max()),
                               "temperatura_media_interior_C": float(theta.mean()+parametros.contorno),
                               "x_hotspot_mm": 1000*pos_x*malha.h,
                               "y_hotspot_mm": 1000*pos_y*malha.h,
                               "maximos_empatados_xy_mm": picos,
                               "densidade_pico_W_mm3": float(fonte.max()/1e9),
                               "residuo_relativo_inf": resultado.residuo_relativo})
                mapa_fontes[cenario] = fonte/1e9
                mapa_temperaturas[cenario] = temperatura
            if n == 31 and cenario == "central":
                for metodo in ("Direto denso", "Direto esparso", *METODOS):
                    if metodo.startswith("Direto"):
                        calc = lambda: resolver_direto(matriz, b, denso=metodo == "Direto denso")
                    else:
                        calc = lambda: resolver_iterativo(malha, b, metodo,
                                                           TOLERANCIA, MAX_ITER, matriz=matriz)
                    comparacao.append(resumo_metodo(metodo, malha, repetir(calc), theta))
        print(f"Cenários térmicos n={n}: balanço de potência validado.", flush=True)
    salvar_csv(pasta, "hotspots.csv", linhas)
    salvar_csv(pasta, "refinamento_termico.csv", refinamento)
    salvar_csv(pasta, "comparacao_hotspot_central.csv", comparacao)
    np.savez_compressed(pasta / "campos_termicos.npz",
                        **{f"q_{k}": v for k, v in mapa_fontes.items()},
                        **{f"T_{k}": v for k, v in mapa_temperaturas.items()})


def calcular_potencia_limite(pasta, parametros):
    malha = Malha(127, parametros.lado)
    matriz = malha.matriz()
    inicio = perf_counter()
    resolver = factorized(matriz.tocsc())
    tempo_fatoracao = perf_counter() - inicio
    linhas, historicos, curvas, sinais = [], [], [], []
    for cenario in CENARIOS:
        fonte = mapa_potencia(malha, parametros, cenario)
        b = malha.vetor_fonte(fonte, parametros.condutividade)

        def temperatura_maxima(alpha):
            if alpha < 0:
                raise ValueError("Escala de potência negativa.")
            theta = resolver(alpha*b)
            return float(parametros.contorno + max(0., theta.max()))

        def g(alpha):
            return temperatura_maxima(alpha) - parametros.limite

        # Fase I: tabelamento e expansão do intervalo até a mudança de sinal.
        a, b_lim = 0., 1.
        sinais.append({"cenario": cenario, "alpha": a, "g_C": g(a)})
        while True:
            valor = g(b_lim)
            sinais.append({"cenario": cenario, "alpha": b_lim, "g_C": valor})
            if valor >= 0:
                break
            b_lim *= 2
            if b_lim > 1e6:
                raise RuntimeError("Não foi possível isolar a raiz térmica.")
        alpha_analitico = ((parametros.limite-parametros.contorno) /
                           (temperatura_maxima(1.)-parametros.contorno))
        for metodo, funcao in (("Bissecção", bisseccao), ("Secante", secante)):
            inicio = perf_counter()
            alpha, hist, chamadas = funcao(g, a, b_lim)
            tempo = perf_counter()-inicio
            assert abs(alpha-alpha_analitico) < 1e-8
            tmax = temperatura_maxima(alpha)
            assert abs(tmax-parametros.limite) < 1e-7
            linhas.append({"cenario": cenario, "metodo": metodo, "a": a, "b": b_lim,
                           "alpha": alpha, "potencia_limite_W": alpha*parametros.potencia,
                           "temperatura_max_C": tmax, "residuo_C": abs(tmax-parametros.limite),
                           "alpha_referencia": alpha_analitico,
                           "erro_alpha": abs(alpha-alpha_analitico),
                           "iteracoes": len(hist), "avaliacoes_g_refinamento": chamadas,
                           "tempo_refinamento_s": tempo, "tempo_fatoracao_compartilhada_s": tempo_fatoracao,
                           "tol_alpha": 1e-9, "tol_g_C": 1e-7})
            historicos.extend({"cenario": cenario, "metodo": metodo, "iteracao": k,
                               "alpha": x, "g_C": gx, "erro_passo_ou_cota": passo}
                              for k, x, gx, passo in hist)
        for alpha in np.linspace(0, 1.1*max(b_lim, 1), 51):
            curvas.append({"cenario": cenario, "alpha": alpha,
                           "potencia_W": alpha*parametros.potencia,
                           "temperatura_max_C": temperatura_maxima(alpha)})
    salvar_csv(pasta, "potencia_limite.csv", linhas)
    salvar_csv(pasta, "isolamento_potencia.csv", sinais)
    salvar_csv(pasta, "historico_zeros.csv", historicos)
    salvar_csv(pasta, "curvas_potencia.csv", curvas)
    print("Potências-limite: bissecção e secante verificadas por solução linear de referência.", flush=True)


def executar_experimentos(pasta):
    pasta = Path(pasta)
    pasta.mkdir(parents=True, exist_ok=True)
    parametros = ParametrosTermicos()
    with threadpool_limits(limits=1):
        ambiente = {"python": sys.version, "numpy": np.__version__, "scipy": scipy.__version__,
                    "plataforma": platform.platform(), "processador": platform.processor(),
                    "bibliotecas_paralelas": threadpool_info(), "precisao": "float64",
                    "repeticoes_tempos": REPETICOES, "tolerancia_iterativos": TOLERANCIA,
                    "max_iter": MAX_ITER, "parametros_termicos": asdict(parametros),
                    "malhas_manufaturadas": MALHAS, "malhas_comparacao": MALHAS_COMPARACAO,
                    "malhas_termicas": [31, 63, 127, 255], "malha_potencia_limite": 127,
                    "cenarios": CENARIOS}
        (pasta / "configuracao.json").write_text(json.dumps(ambiente, indent=2, ensure_ascii=False), encoding="utf-8")
        validar_e_comparar(pasta)
        estudar_tolerancia(pasta)
        estudar_hotspots(pasta, parametros)
        calcular_potencia_limite(pasta, parametros)
