# cuadratureMkDocs/cuadrature.py
"""
Módulo `cuadrature` para integración usando cuadratura gaussiana.

Este módulo permite aproximar integrales definidas utilizando los polinomios de Legendre
y cuadratura de Gauss.

Funciones principales:

- `gaussxw(N)` - Calcula puntos y pesos para cuadratura Gaussiana de -1 a 1.
- `gaussxwab(a, b, x, w)` - Escala los puntos y pesos al intervalo [a, b].
- `funcInt(x)` - Función de ejemplo a integrar.
- `intGauss(...)` - Aproxima la integral usando los anteriores.
- `evaluacionIntGaus(...)` - Evalúa convergencia de la integral para diferentes N.
"""
from scipy.special import legendre
import numpy as np

def gaussxw(N):
    """Calcula los puntos de colocación y los pesos para utilizar la cuadratura gaussiana con los polinomios de 
    Legente solamente en el intervalo [-1 a 1] para N subdivisiones.    

    Examples:
        >>> gaussxw(2)
        (array([-0.57735027,  0.57735027]), array([1., 1.]))

    Args:
        N (int): Número de subdivisiones.

    Returns:
          (tuple) [numpy.ndarray, numpy.ndarray]: retorna una tupla (x.w) en donde:
        x (numpy.ndarray): puntos de colocación.
        w (numpy.ndarray): pesos.

    """
    x, w = np.polynomial.legendre.leggauss(N)
    
    return x, w

def gaussxwab(a, b, x, w):
    """Escala los puntos y pesos de la cuadratura gaussiana de [-1,1] a [a,b].

    Examples:
        >>> gaussxwab(1,3, gaussxw(2)[0], gaussxw(2)[1])
        (array([1.42264973, 2.57735027]), array([1., 1.]))
            
    Args:
        a (int): límite inferior de la integral.
        b (int): límite superior de la integral.
        x (numpy.ndarray): puntos de colocación sin escalar.
        w (numpy.ndarray): pesos sin escalar.

    Returns:
              (tuple) [numpy.ndarray, numpy.ndarray]: retorna una tupla (x.w) en donde:
            x (numpy.ndarray): puntos de colocación escalados.
            w (numpy.ndarray): pesos escalados.

    """
    return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w

def funcInt(x):
    """función que se desea integrar: x^6 - x^2sin(x).

    Examples:
        >>> funcInt(2)
        np.float64(67.0272099812317)

    Args:
        x (float): variable independiente de la función.

    Returns:
        (float): la función evaluada en x.

    """

    return x**6-x**2*np.sin(2*x)
    
def intGauss(gaussPuntoPeso, gaussEscalaAB, puntoA, puntoB, N, func):
    """Implementación del método de Gauss para aproximar integrales definidas.
        
    Esta función utiliza las funciones previamente definidas `gaussxw` y `gaussxwab`
    para calcular los puntos de colocación y pesos, y luego aproximar la integral 
    en el intervalo [puntoA, puntoB].

    Examples:
        >>> intGauss(gaussxw, gaussxwab, 1, 3, 10, funcInt)
        np.float64(317.3442466738264)

    Args:
        gaussPuntoPeso (function): función que devuelve los puntos de colocación y los pesos.
                               Aquí se debe pasar "gaussxw" definida anteriormente.
        gaussEscalaAB (function): función que escala los puntos y pesos al intervalo [puntoA,puntoB].
                              Aquí se debe pasar "gaussxab" definida anteriormente.
        puntoA (int): límite inferior de la integral.
        puntoB (int): límite superior de la integral.
        N (int): número de subdivisiones (puntos de colocación).
        func (function): función que se desea integrar.

    Returns:
        (float): valor aproximado del valor de la integral de la función deseada  en el intervalo [a, b].

    """
    

    puntosColocN=gaussPuntoPeso(N)[0]
    pesosN=gaussPuntoPeso(N)[1]
    puntosPesosEscalN=gaussEscalaAB(puntoA, puntoB, puntosColocN, pesosN)
    imagenesEscalN=func(puntosPesosEscalN[0])
    return np.sum(imagenesEscalN*puntosPesosEscalN[1])

def evaluacionIntGauss(intG, gaussPuntoPeso, gaussEscalaAB, puntoA, puntoB, N, func, tolerancia): 
    """Evalúa la integral usando "intGauss" para distintos valores de N y retorna el valor de convergencia.

    El número de puntos de cuadratura crece desde 1 hasta N. Cuando la diferencia entre 
    valores sucesivos de la integral es menor que la tolerancia definida, se considera 
    que la integral ha convergido y se devuelve el valor de la integral.

    Durante la evaluación, se imprime en pantalla el valor de la integral para cada N,
    y se indica cuándo se alcanza la convergencia.

    Si con el número de N dado no se alcanza convergencia, retorna None y se indica en la pantalla.

    Examples:
        >>> evaluacionIntGauss(intGauss, gaussxw, gaussxwab, 1, 3, 10, funcInt, 1e-6)
        Para N = 1: 134.0544199624634
        Para N = 2: 306.8199344959197
        Para N = 3: 317.264151733829
        Para N = 4: 317.3453903341579
        Para N = 5: 317.34422672196945
        Para N = 6: 317.34424688999616
        Para N = 7: 317.3442466722262
        Se alcanza la convergencia con N = 7, entonces se toma como valor exacto
        np.float64(317.3442466722262)

        >>> evaluacionIntGauss(intGauss, gaussxw, gaussxwab, 1, 3, 10, funcInt, 1e-20)
        Para N = 1: 134.0544199624634
        Para N = 2: 306.8199344959197
        Para N = 3: 317.264151733829
        Para N = 4: 317.3453903341579
        Para N = 5: 317.34422672196945
        Para N = 6: 317.34424688999616
        Para N = 7: 317.3442466722262
        Para N = 8: 317.3442466738354
        Para N = 9: 317.3442466738262
        Para N = 10: 317.3442466738264
        Con los N dados no se alcanza la convergencia


    Args:
        intG (function): función que calcula la integral. 
                         Aquí se debe pasar "intGauss" definida anteriormente.
        gaussPuntoPeso (function): función para obtener puntos y pesos.
                                   Aquí se debe pasar "gausswx" definida anteriormente.
        gaussEscalaAB (function): función para escalar puntos y pesos al intervalo [a, b].
                                  Aquí se debe pasar "gausswxab" definida anteriormente.
        puntoA (int): límite inferior de la integral.
        puntoB (int): límite superior de la integral.
        N (int): número de subdivisiones (puntos de colocación).
        func (function): función a integrar.
        tolerancia (float): error máximo aceptable para considerar la integral como convergente.

    Returns:
        (float) or (None): Valor aproximado de la integral cuando se alcanza la convergencia.
                       Devuelve None si no se alcanza convergencia con los N dados.
    """
    Iant = None
    for i in range(1, N+1):
        I = intG(gaussPuntoPeso, gaussEscalaAB, puntoA, puntoB, i, func)
        print(f"Para N = {i}:", I)
        if Iant is not None:
            ErrorRel = abs((I-Iant))
            if ErrorRel< tolerancia:
                print(f"Se alcanza la convergencia con N = {i}, entonces se toma como valor exacto")
                return I
                
        Iant = I
    print("Con los N dados no se alcanza la convergencia")


