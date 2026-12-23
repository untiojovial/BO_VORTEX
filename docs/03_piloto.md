# Pilotos y resultados negativos

Datos exploratorios. Los tamaños del protocolo salen de aquí. Los resultados de confirmación están en el [manuscrito](05_manuscrito.md); la ventaja secuencial que se intuye en E2-B **no se confirmó**. Semillas base 11, 21 y 31. Los corchetes son intervalos bootstrap del 95 % entre familias.

## E0. Un defecto y signo binario

720 configuraciones: K = 4, 8, 16, 32; b = 2, 8, 20; η = 0,3, 0,7, 0,99; σ entre 0,1 y 1,5; peso secundario ε = 0, 0,001, 0,01, 0,1.

| ε | casos en que conviene consultar el disco | reducción de riesgo frente al KG puntual, mediana [mín., máx.] |
|---|---|---|
| 0 | 100 % | 47 % [4 %, 99 %] |
| 0,001 | 100 % | 46 % [2 %, 98 %] |
| 0,01 | 84 % | 28 % [0 %, 93 %] |
| 0,1 | 11 % | 0 % [0 %, 38 %] |

Con ε = 0 el KG puntual está empatado en todo el menú. La comparación supone que no aprende nada del signo.

En el testigo de la propuesta la reducción calculada es 97,0 % con ε = 0,001, frente al 95,2 % garantizado, y 80,9 % con ε = 0,01, frente al 78,9 % garantizado. El 95 % es un caso extremo: basta un modo secundario con peso 0,1 para que consultar el disco deje de convenir en casi todas las configuraciones.

La brecha entre la mejor política calculada y la cota inferior es pequeña a K alto (mediana del 0,8 % a K = 16) y llega al 43 % en el peor caso de K = 4.

## E1. Varios defectos, fase conocida, amplitud incierta

14 familias, 1 a 5 defectos, 8 hipótesis de amplitud, 36 consultas, K = 20, σ = 0,2. Para cada consulta se calcula el valor esperado bajo el modelo, sin Monte Carlo sobre la verdad.

| Método | fracción del valor alcanzable | riesgo frente a la biblioteca | s por decisión |
|---|---|---|---|
| KG con biblioteca de políticas | 0,995 [0,989, 1,000] | 0 | 1,5 |
| Transporte con `w_K` | 0,990 [0,979, 1,000] | +0,0 % [−0,2, +0,1] | 2,9 |
| Transporte límite | 0,942 [0,832, 1,000] | −0,1 % [−0,3, +0,2] | 2,5 |
| Máxima información del campo | 0,842 [0,698, 0,943] | +2,8 % [+0,7, +6,1] | < 0,1 |
| Máxima varianza | 0,643 [0,460, 0,804] | +5,0 % [+2,4, +8,5] | < 0,1 |
| KG puntual, empate al azar | 0,443 [0,370, 0,519] | +8,2 % [+6,0, +10,7] | < 0,1 |

- El KG puntual vale 5·10⁻⁹ como máximo en todas las consultas. La paradoja se reproduce con varios defectos.
- **Negativo.** El transporte no es más rápido que el KG acoplado con biblioteca.
- **Negativo.** Con amplitudes aleatorias la ganancia frente a rivales sensatos es de unos pocos puntos, no del 95 %.

## E2-A. GP con fase y amplitud desconocidas, un paso

16 familias, 10 observaciones iniciales, K = 12.

| Método | fracción del mejor valor de un paso |
|---|---|
| KG con biblioteca | 1,000 |
| Transporte con `w_K` | 0,999 |
| Transporte límite | 0,998 |
| **KG puntual** | **0,991** [0,979, 1,000] |
| Máxima varianza | 0,728 |
| Aleatoria | 0,404 |

**Negativo y central.** En un GP genérico el coste topológico supone el 0,2 % de la recompensa y el KG puntual ya es casi óptimo. El transporte límite elige peor que el KG puntual en el 19 % de las familias y mejor en el 12 %.

## E2-B. Cinco pasos, tres escenarios

10 semillas por escenario. Ventaja media de la biblioteca sobre el KG puntual, en unidades de recompensa: +0,030 [−0,020, +0,103] bien especificado, +0,025 [−0,004, +0,057] con escala errónea, +0,044 [+0,009, +0,094] con segundo armónico. Demasiado ruido para concluir; por eso H4 usa 64 semillas.

## E3. Interpretación robótica

**Primer armónico.** Recompensa geométrica por holgura de un vástago frente a postes. R² en ángulos reservados: 0,37, 0,52 y 0,66 según la suavidad. El modelo `Re(F e^{-ika})` no describe esta recompensa. Decidir con él pierde poco, un 2 % o menos del margen, pero el criterio fijado en la propuesta era el residuo.

**Memoria.** Mismo límite de giro por unidad de recorrido, 400 trayectorias rectas por campo:

| Controlador | pérdida relativa |
|---|---|
| Sin memoria, K-Lipschitz | 0,036 |
| Dos ramas con histéresis | 0,024 |
| Con memoria, gira hacia la fase más próxima | 0,0004 |

La memoria elimina el 99 % del coste. El problema existe solo si se exige una función fija de la posición.

## Incidencias

1. **Primer piloto de E1, descartado.** Con Gauss–Hermite de 3 nodos por componente el KG puntual salía 0,013 en lugar de 0. Ese error superaba a la señal y hacía parecer mala a la biblioteca. Se cambió la cuadratura y se repitió con las mismas semillas.
2. **Atajo por el borde.** La primera versión del grafo dejaba que los caminos entre ceros pasaran por el nodo borde. Lo detectó una prueba de distancias.
3. **Proxy sesgado.** La versión nodal del transporte subestimaba hasta un 18 %. Se sustituyó por Simpson, con error menor del 5 %.
4. **Cuadratura con picos en E0.** 72 aparentes violaciones de las cotas de exceso eran error de Gauss–Hermite sobre `|tanh|`. Con cuadratura partida no queda ninguna.

## Sin hacer

El comparador de suavizado, la entropía de óptimos locales en un paso y los pares próximos se hicieron después: ver [E4](06_exploratorio_e4.md).

- Entropía de óptimos locales en varios pasos.
- Certificación aritmética de la cota inferior: las distancias del grafo tienen un error de un 0,5 % por exceso.
