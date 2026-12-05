"""Discretização de Poisson em uma placa quadrada com contorno isotérmico."""
from dataclasses import dataclass

import numpy as np
from scipy.sparse import diags, eye, kron


@dataclass(frozen=True)
class Malha:
    n: int  # nós interiores por direção
    lado: float = 1.0

    def __post_init__(self):
        if self.n < 1 or self.lado <= 0:
            raise ValueError("A malha deve ter n >= 1 e lado positivo.")

    @property
    def h(self):
        return self.lado / (self.n + 1)

    def coordenadas(self):
        eixo = np.linspace(0, self.lado, self.n + 2)[1:-1]
        return np.meshgrid(eixo, eixo, indexing="xy")

    def matriz(self):
        """Matriz adimensional do estêncil de cinco pontos, em CSR."""
        bloco = diags([-np.ones(self.n - 1), 2 * np.ones(self.n),
                       -np.ones(self.n - 1)], [-1, 0, 1], format="csr")
        identidade = eye(self.n, format="csr")
        return (kron(identidade, bloco, format="csr") + kron(bloco, identidade, format="csr")).tocsr()

    def vetor_fonte(self, fonte, condutividade=1.0):
        """b = h² q/k para a incógnita theta = T - T_contorno."""
        fonte = np.asarray(fonte, dtype=float)
        if fonte.shape != (self.n, self.n) or condutividade <= 0:
            raise ValueError("Dimensão da fonte ou condutividade inválida.")
        if not np.isfinite(fonte).all():
            raise ValueError("A fonte deve ser finita.")
        return (self.h**2 / condutividade * fonte).ravel()

    def campo(self, theta, contorno=0.0):
        campo = np.full((self.n + 2, self.n + 2), contorno, dtype=float)
        campo[1:-1, 1:-1] += np.asarray(theta).reshape(self.n, self.n)
        return campo

    def condicionamento(self):
        """Razão exata dos autovalores extremos para este operador SPD."""
        angulo = np.pi / (2 * (self.n + 1))
        return float((np.cos(angulo) / np.sin(angulo))**2)

    def raio_jacobi(self):
        return float(np.cos(np.pi / (self.n + 1)))

    def omega_sor(self):
        return float(2 / (1 + np.sin(np.pi / (self.n + 1))))


@dataclass(frozen=True)
class ParametrosTermicos:
    # Cenário ilustrativo: não representa uma GPU comercial específica.
    lado: float = 0.020  # m
    espessura: float = 0.0005  # m
    condutividade: float = 130.0  # W/(m K), constante assumida
    contorno: float = 40.0  # graus Celsius
    limite: float = 85.0  # graus Celsius, limite escolhido para o cenário
    potencia: float = 15.0  # W dissipados nesta placa idealizada
    sigma_relativo: float = 0.08


# Coordenadas normalizadas e pesos das fontes de calor.
CENARIOS = {
    "uniforme": (),
    "central": ((0.50, 0.50, 1.0),),
    "periferico": ((0.20, 0.50, 1.0),),
    "dois_separados": ((0.30, 0.50, 0.5), (0.70, 0.50, 0.5)),
    "dois_proximos": ((0.42, 0.50, 0.5), (0.58, 0.50, 0.5)),
}


def solucao_manufaturada(malha):
    """T = sin(pi*x/L) sin(pi*y/L), q = -laplaciano(T), k = 1."""
    x, y = malha.coordenadas()
    exata = np.sin(np.pi * x / malha.lado) * np.sin(np.pi * y / malha.lado)
    fonte = 2 * (np.pi / malha.lado)**2 * exata
    return exata.ravel(), malha.vetor_fonte(fonte)


def mapa_potencia(malha, parametros, cenario, potencia=None):
    """Fonte volumétrica q [W/m³], normalizada por quadratura nodal interior."""
    potencia = parametros.potencia if potencia is None else potencia
    if potencia < 0 or parametros.espessura <= 0 or parametros.sigma_relativo <= 0:
        raise ValueError("Parâmetros térmicos inválidos.")
    x, y = malha.coordenadas()
    x, y = x / malha.lado, y / malha.lado
    if cenario == "uniforme":
        perfil = np.ones_like(x)
    else:
        perfil = np.zeros_like(x)
        for centro_x, centro_y, peso in CENARIOS[cenario]:
            gaussiana = np.exp(-((x - centro_x)**2 + (y - centro_y)**2)
                               / (2 * parametros.sigma_relativo**2))
            # Cada região recebe a fração de potência especificada.
            perfil += peso * gaussiana / gaussiana.sum()
    return potencia * perfil / (perfil.sum() * malha.h**2 * parametros.espessura)


def potencia_dissipada(malha, parametros, fonte):
    return float(np.sum(fonte) * malha.h**2 * parametros.espessura)


def fluxo_contorno(theta, malha, parametros):
    """Balanço discreto: soma das quatro faces laterais que recebem calor."""
    u = np.asarray(theta).reshape(malha.n, malha.n)
    # Cada face: k*d*h*(theta/h) = k*d*theta; cantos interiores têm duas faces.
    return float(parametros.condutividade * parametros.espessura *
                 (u[0, :].sum() + u[-1, :].sum() +
                  u[:, 0].sum() + u[:, -1].sum()))
