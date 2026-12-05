import unittest

import numpy as np

from metodos import bisseccao, resolver_direto, resolver_iterativo, secante
from modelo import (CENARIOS, Malha, ParametrosTermicos, fluxo_contorno,
                    mapa_potencia, potencia_dissipada, solucao_manufaturada)


class TesteModelo(unittest.TestCase):
    def test_matriz_estencil(self):
        matriz = Malha(2).matriz().toarray()
        esperada = [[4, -1, -1, 0], [-1, 4, 0, -1],
                    [-1, 0, 4, -1], [0, -1, -1, 4]]
        np.testing.assert_array_equal(matriz, esperada)

    def test_matriz_esparsa_e_positiva(self):
        malha = Malha(7)
        matriz = malha.matriz()
        self.assertEqual(matriz.nnz, 5*7**2-4*7)
        np.testing.assert_array_equal(matriz.toarray(), matriz.toarray().T)
        self.assertGreater(np.linalg.eigvalsh(matriz.toarray()).min(), 0)
        self.assertAlmostEqual(np.linalg.cond(matriz.toarray()), malha.condicionamento(), places=10)

    def test_raios_espectrais(self):
        malha = Malha(7)
        matriz = malha.matriz().toarray()
        cores = np.indices((7, 7)).sum(axis=0).ravel() % 2
        ordem = np.argsort(cores, kind="stable")
        matriz = matriz[np.ix_(ordem, ordem)]
        diagonal = np.diag(np.diag(matriz))
        inferior = np.tril(matriz, -1)
        superior = np.triu(matriz, 1)
        omega = malha.omega_sor()
        jacobi = -np.linalg.solve(diagonal, inferior + superior)
        seidel = -np.linalg.solve(diagonal + inferior, superior)
        sor = np.linalg.solve(diagonal + omega * inferior,
                              (1 - omega) * diagonal - omega * superior)
        for operador, raio in ((jacobi, malha.raio_jacobi()),
                               (seidel, malha.raio_jacobi()**2),
                               (sor, omega - 1)):
            self.assertAlmostEqual(max(abs(np.linalg.eigvals(operador))),
                                   raio, places=6)

    def test_solucao_discreta_manufaturada(self):
        malha = Malha(15)
        exata, b = solucao_manufaturada(malha)
        autovalor = 8 * np.sin(np.pi / (2 * (malha.n + 1)))**2
        esperada = b / autovalor
        resultado = resolver_direto(malha.matriz(), b)
        np.testing.assert_allclose(resultado.solucao, esperada, atol=1e-12)
        self.assertGreater(np.max(np.abs(esperada - exata)), 0)

    def test_ordem_espacial(self):
        erros = []
        for n in (7, 15, 31):
            malha = Malha(n)
            exata, b = solucao_manufaturada(malha)
            solucao = resolver_direto(malha.matriz(), b).solucao
            erros.append(np.max(np.abs(solucao-exata)))
        for anterior, atual in zip(erros, erros[1:]):
            self.assertGreater(np.log2(anterior/atual), 1.95)
            self.assertLess(np.log2(anterior/atual), 2.1)

    def test_solucao_constante(self):
        malha = Malha(5)
        b = np.zeros(25)
        np.testing.assert_array_equal(malha.campo(b, 40), np.full((7, 7), 40.))
        for metodo in ("Jacobi", "Gauss-Seidel", "SOR"):
            resultado = resolver_iterativo(malha, b, metodo)
            self.assertTrue(resultado.convergiu)
            self.assertEqual(resultado.iteracoes, 0)

    def test_metodos_mesma_solucao(self):
        malha = Malha(15)
        _, b = solucao_manufaturada(malha)
        matriz = malha.matriz()
        ref = resolver_direto(matriz, b, denso=True)
        esparso = resolver_direto(matriz, b)
        np.testing.assert_allclose(esparso.solucao, ref.solucao, atol=1e-12, rtol=0)
        for metodo in ("Jacobi", "Gauss-Seidel", "SOR"):
            with self.subTest(metodo=metodo):
                resultado = resolver_iterativo(malha, b, metodo)
                self.assertTrue(resultado.convergiu)
                self.assertLessEqual(resultado.residuo_relativo, 1e-8)
                self.assertLessEqual(resultado.passo_relativo, 1e-8)
                np.testing.assert_allclose(resultado.solucao, ref.solucao, atol=2e-8, rtol=0)

    def test_limite_iteracoes(self):
        malha = Malha(7)
        _, b = solucao_manufaturada(malha)
        resultado = resolver_iterativo(malha, b, "Jacobi", max_iter=1)
        self.assertFalse(resultado.convergiu)
        self.assertEqual(resultado.iteracoes, 1)
        with self.assertRaises(ValueError):
            resolver_iterativo(malha, b, "SOR", omega=2)

    def test_potencia_e_fluxo(self):
        p = ParametrosTermicos()
        malha = Malha(31, p.lado)
        for cenario in CENARIOS:
            with self.subTest(cenario=cenario):
                fonte = mapa_potencia(malha, p, cenario)
                self.assertAlmostEqual(potencia_dissipada(malha, p, fonte), p.potencia, places=11)
                b = malha.vetor_fonte(fonte, p.condutividade)
                theta = resolver_direto(malha.matriz(), b).solucao
                self.assertAlmostEqual(fluxo_contorno(theta, malha, p), p.potencia, places=9)
                self.assertGreater(theta.min(), 0)
                campo = malha.campo(theta, p.contorno)
                np.testing.assert_array_equal(campo[0], np.full(33, p.contorno))

    def test_linearidade_e_localizacao(self):
        p = ParametrosTermicos()
        malha = Malha(31, p.lado)
        matriz = malha.matriz()
        b = malha.vetor_fonte(mapa_potencia(malha, p, "central"), p.condutividade)
        t = resolver_direto(matriz, b).solucao
        dupla = resolver_direto(matriz, 2*b).solucao
        np.testing.assert_allclose(dupla, 2*t, atol=1e-10)
        self.assertEqual(np.unravel_index(t.argmax(), (31, 31)), (15, 15))
        np.testing.assert_allclose(t.reshape(31, 31), t.reshape(31, 31)[::-1], atol=1e-10)

    def test_busca_de_zeros(self):
        for metodo in (bisseccao, secante):
            raiz, _, _ = metodo(lambda x: 3*x-2, 0, 1)
            self.assertAlmostEqual(raiz, 2/3, places=8)
        with self.assertRaises(ValueError):
            bisseccao(lambda x: x*x+1, 0, 1)

    def test_raiz_termica(self):
        p = ParametrosTermicos()
        malha = Malha(15, p.lado)
        matriz = malha.matriz()
        b = malha.vetor_fonte(mapa_potencia(malha, p, "central"), p.condutividade)
        theta = resolver_direto(matriz, b).solucao
        referencia = (p.limite-p.contorno)/theta.max()

        def g(alpha):
            return p.contorno + resolver_direto(matriz, alpha*b).solucao.max() - p.limite

        for metodo in (bisseccao, secante):
            raiz, _, _ = metodo(g, 0, 2*referencia)
            self.assertAlmostEqual(raiz, referencia, places=8)
            self.assertLess(abs(g(raiz)), 1e-7)


if __name__ == "__main__":
    unittest.main()
