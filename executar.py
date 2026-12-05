"""Executa testes, experimentos e geração das figuras em uma única chamada."""
import argparse
import unittest
from pathlib import Path

from threadpoolctl import threadpool_limits

from experimentos import executar_experimentos
from graficos import gerar_graficos


if __name__ == "__main__":
    raiz = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--saida", type=Path, default=raiz / "resultados")
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        suite = unittest.defaultTestLoader.discover(str(raiz / "tests"))
        resultado = unittest.TextTestRunner(verbosity=2).run(suite)
    if not resultado.wasSuccessful():
        raise SystemExit(1)
    executar_experimentos(args.saida)
    gerar_graficos(args.saida)
    print("Projeto concluído: testes, experimentos e figuras validados.")
