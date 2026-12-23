# Cuarto protocolo: la ley de pérdida en configuraciones nuevas (E7)

Fijado el 23 de diciembre de 2026 **antes** de ejecutar las semillas nuevas. Familia distinta de H1–H12, que no se reabren.

## Por qué

H12 se confirmó: el coste de transporte predice la pérdida con R² = 0,94. Al revisarlo después aparecieron dos debilidades:

1. **Contar vórtices ya da R² = 0,88 y 0,91** con el mismo ajuste. Gran parte del R² viene de mezclar niveles de turbulencia.
2. La recta no se trasladaba a D/r0 = 12.

La ordenada de los cuatro ajustes resultó casi proporcional a paso/r0. De ahí sale una ley con dos constantes para todas las configuraciones. **Es exploratoria: la forma se eligió mirando los datos de E6.** Este protocolo la pone a prueba donde no se ha mirado.

## Leyes congeladas

`d` es el paso entre actuadores con radio de pupila 1. Pérdida `P = 1 − √rendimiento` de la mejor superficie encontrada. Las constantes salen de los 300 campos y pasos de E6 sin ruido (`experiments/ajuste_ley.py`).

| Descriptor | Ley | α | β | RMSE en E6 |
|---|---|---|---|---|
| **T**, corte con peso `\|F\|` | `−log(1−P) = αdT + βd/r0` | 1,21497 | 0,07789 | 0,0117 |
| √N, número de vórtices | `P = αd√N + βd/r0` | 0,10019 | 0,02441 | 0,0232 |
| T₁, longitud de corte sin peso | `P = αdT₁ + βd/r0` | 0,52761 | 0,06982 | 0,0144 |

A cada rival se le da la mejor de cuatro variantes (N o √N, lineal o saturada; T₁ lineal o saturada). T₁ se optimiza aparte: no es la longitud del corte de T.

## Configuraciones nuevas

D/r0 = 5, 10 y 16; Rytov 0,4 y 0,8; paso de 4 y 8 puntos de malla por píxel (`d` = 0,15 y 0,30). Ningún valor coincide con los de E6. Dominio de 7,2 radios. Semilla base **9501, n = 40**. Sin piloto de la ley: solo se ha mirado la intensidad media del simulador en estas configuraciones (semilla 97).

E6 cubrió paso/r0 de 0,45 a 1,35. El contraste usa las celdas con paso/r0 ≤ 1,5 (de 0,375 a 1,5). La celda con 2,4 se informa aparte: la cámara submuestrea r0 y se espera que la ley falle.

## Hipótesis

Unidad: la semilla. Bootstrap de 10 000 réplicas al 98,33 %, Bonferroni para tres.

- **H13.** El RMSE de la ley con T es menor que 0,02.
- **H14.** T predice mejor que contar vórtices: RMSE(√N) − RMSE(T) > 0.
- **H15.** El peso de amplitud importa: RMSE(T₁) − RMSE(T) > 0.

## Reglas de decisión

- Si H13 falla, el manuscrito dirá que la ley hay que calibrarla en cada configuración, como ya dice.
- Si H14 falla, se retira la afirmación de que el transporte aporta algo a la predicción.
- Si H15 falla, se dirá que basta la longitud de corte y que el peso del Teorema B no se aprecia.
- Se publicará el R² **dentro de celda** (configuración, Rytov y paso fijos), no solo el global.

## Limitaciones conocidas

- `T` se mide sobre aristas horizontales y verticales, que alargan los cortes oblicuos hasta un 41 %. El valor de α no es una comprobación de la constante del Teorema B.
- La ley describe este simulador y este tipo de espejo. No se ha derivado de los teoremas; solo su primer término está motivado por ellos.
- Los campos de distinta configuración con la misma semilla comparten números aleatorios. Por eso la unidad es la semilla.
