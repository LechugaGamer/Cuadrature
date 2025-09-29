# Tutorial de Uso

```python
from cuadrature import gaussxw, gaussxwab, intGauss, evaluacionIntGaus, funcInt
#Para la integral aproximada en el intervalo de [1,3] con 10 puntos de colocación.
resultadoInt = intGauss(gaussxw, gaussxwab, 1, 3, 10, funcInt)
print("Resultado:", resultadoInt)
#Para encontrar la cantidad N para la convergencia en relación con un valor dado de tolerancia.
evaluacionIntGaus(intGauss, gaussxw, gaussxwab, 1, 3, 10, funcInt, 1e-6)
```
Salida esperada:

 Resultado: 317.3442466738263



 Para N = 1: 134.0544199624634

 Para N = 1: 134.0544199624634

 Para N = 2: 306.8199344959197

 Para N = 3: 317.264151733829

 Para N = 4: 317.3453903341579
 
 Para N = 5: 317.34422672196956
 
 Para N = 6: 317.34424688999604
 
 Para N = 7: 317.3442466722265
 
 Se alcanza la convergencia con N = 7, entonces se toma como valor exacto
