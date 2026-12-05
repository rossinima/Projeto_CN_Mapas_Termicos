"""Solvers lineares e busca de zeros implementados para o projeto."""
from dataclasses import dataclass
from time import perf_counter

import numpy as np
from scipy.sparse.linalg import spsolve


@dataclass
class Resultado:
    solucao: np.ndarray
    iteracoes: int
    segundos: float
    residuo: float
    residuo_relativo: float
    passo_relativo: float
    convergiu: bool
    historico: list


def norma_inf(vetor):
    return float(np.max(np.abs(vetor)))


def resolver_direto(matriz, b, denso=False):
    inicio = perf_counter()
    solucao = (np.linalg.solve(matriz.toarray(), b) if denso
               else spsolve(matriz, b))
    segundos = perf_counter() - inicio
    residuo = norma_inf(b - matriz @ solucao)
    relativo = residuo / max(norma_inf(b), np.finfo(float).tiny)
    return Resultado(solucao, 0, segundos, residuo, relativo, 0.0,
                     relativo <= 1e-8, [])


def resolver_iterativo(malha, b, metodo, tolerancia=1e-8,
                       max_iter=100_000, omega=None, matriz=None):
    """Jacobi ou GS/SOR em ordem xadrez, com resíduo e passo relativos.

    O estêncil é equivalente à matriz CSR; vizinhos têm cores opostas.
    Uma iteração de GS/SOR é uma varredura completa das duas cores.
    """
    if metodo not in ("Jacobi", "Gauss-Seidel", "SOR"):
        raise ValueError("Método desconhecido.")
    if tolerancia <= 0 or max_iter < 1:
        raise ValueError("Tolerância ou limite de iterações inválido.")
    omega = malha.omega_sor() if metodo == "SOR" and omega is None else omega
    if metodo != "SOR":
        omega = 1.0
    if not 0 < omega < 2:
        raise ValueError("SOR requer 0 < omega < 2.")
    n = malha.n
    b = np.asarray(b, dtype=float).ravel()
    if b.size != n*n or not np.isfinite(b).all():
        raise ValueError("Vetor b inválido.")
    matriz = malha.matriz() if matriz is None else matriz
    fonte = b.reshape(n, n)
    u = np.zeros((n + 2, n + 2), dtype=float)
    interior = u[1:-1, 1:-1]
    cor = np.indices((n, n)).sum(axis=0) % 2 == 0
    escala = max(norma_inf(b), np.finfo(float).tiny)
    historico = []
    inicio = perf_counter()
    if not np.any(b):
        return Resultado(interior.ravel().copy(), 0, perf_counter()-inicio,
                         0., 0., 0., True, [(0, 0., 0.)])

    def proposta():
        return (fonte + u[:-2, 1:-1] + u[2:, 1:-1] +
                u[1:-1, :-2] + u[1:-1, 2:]) / 4

    for iteracao in range(1, max_iter + 1):
        anterior = interior.copy()
        if metodo == "Jacobi":
            interior[:] = proposta()
        else:
            # Atualiza a primeira cor, depois utiliza esses valores na segunda.
            for mascara in (cor, ~cor):
                novo = proposta()
                interior[mascara] += omega * (novo[mascara] - interior[mascara])
        solucao = interior.ravel()
        residuo = norma_inf(b - matriz @ solucao)
        relativo = residuo / escala
        passo = norma_inf(interior - anterior) / max(norma_inf(interior),
                                                      np.finfo(float).tiny)
        if iteracao == 1 or iteracao % 10 == 0 or (relativo <= tolerancia and passo <= tolerancia):
            historico.append((iteracao, relativo, passo))
        if relativo <= tolerancia and passo <= tolerancia:
            break
    else:
        historico.append((iteracao, relativo, passo))
    segundos = perf_counter() - inicio
    return Resultado(solucao.copy(), iteracao, segundos, residuo, relativo,
                     passo, relativo <= tolerancia and passo <= tolerancia, historico)


def bisseccao(funcao, a, b, tol_x=1e-9, tol_f=1e-7, max_iter=200):
    """Refina intervalo com mudança de sinal, registra avaliações e histórico."""
    if not a < b or min(tol_x, tol_f) <= 0 or max_iter < 1:
        raise ValueError("Intervalo ou tolerância inválida.")
    fa, fb = funcao(a), funcao(b)
    avaliacoes = 2
    if fa == 0 or fb == 0:
        return (a if fa == 0 else b), [], avaliacoes
    if np.sign(fa) == np.sign(fb):
        raise ValueError("A bissecção requer mudança de sinal.")
    historico = []
    for k in range(1, max_iter + 1):
        meio = (a+b)/2
        fm = funcao(meio)
        avaliacoes += 1
        historico.append((k, meio, fm, (b-a)/2))
        if fm == 0 or ((b-a)/2 <= tol_x and abs(fm) <= tol_f):
            return meio, historico, avaliacoes
        if np.sign(fa) != np.sign(fm):
            b = meio
        else:
            a, fa = meio, fm
    raise RuntimeError("Bissecção não convergiu.")


def secante(funcao, x0, x1, tol_x=1e-9, tol_f=1e-7, max_iter=200):
    if min(tol_x, tol_f) <= 0 or max_iter < 1 or x0 == x1:
        raise ValueError("Chutes ou tolerância inválidos.")
    f0, f1 = funcao(x0), funcao(x1)
    avaliacoes = 2
    historico = []
    if f0 == 0 or f1 == 0:
        return (x0 if f0 == 0 else x1), historico, avaliacoes
    for k in range(1, max_iter + 1):
        if abs(f1-f0) <= np.finfo(float).eps * max(abs(f1), abs(f0), 1.):
            raise RuntimeError("Denominador da secante muito pequeno.")
        novo = x1 - f1 * (x1-x0)/(f1-f0)
        fn = funcao(novo)
        avaliacoes += 1
        passo = abs(novo-x1)
        historico.append((k, novo, fn, passo))
        if fn == 0 or (passo <= tol_x and abs(fn) <= tol_f):
            return novo, historico, avaliacoes
        x0, f0, x1, f1 = x1, f1, novo, fn
    raise RuntimeError("Secante não convergiu.")
