# Método de la Cuadratura Gaussiana

La idea principal se da por:

$$
\int_a^b f(x) \, dx \approx \sum_{k=1}^{N} w_k f(x_k)
$$

Donde $w_k$ son los pesos y $x_k$ son los puntos de colocación. Aquí, los puntos de muestreo no son equidistantes.

Ahora, en el apéndice C de Newman - Computational Physics se presenta una regla universal para escoger dichos pesos y puntos: los $x_k$ corresponden a las N raices de los polinomios de Legendre de orden N y los pesos se eligen tal que:
$$
\displaystyle w_k = \left[\frac{2}{1-x^2}\left(\frac{dP_N}{dx}\right)^{-2}\right]_{x={x_k}}
$$

Con ello, para poder obtener los polinomios de Legendre se puede utilizar SciPy entonces en el scrpt se debe hacer:from scipy.special import legendre. Luego los polinomios de legendre de orden N se llaman con "legendre(N)". Ahora, la función, en conjunto con numpy, que calcula los N pesos y los N puntos de colocación es: np.polynomial.legendre.leggauss(N). 

Una vez encontrado los pesos y los puntos de muestreo, la forma de aproximar la integral es trivial, vasta con sumar de la manera en que se determinó al inicio:
$$
\int_a^b f(x) \, dx \approx \sum_{k=1}^{N} w_k f(x_k)
$$
 
