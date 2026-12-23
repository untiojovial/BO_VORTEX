# E4. Análisis exploratorios posteriores a la confirmación

Se decidieron después de ver la confirmación. **No son contrastes** y no cambian el resultado de H1–H4. Código: `experiments/e4.py`. Los corchetes son intervalos bootstrap del 95 % entre familias.

## R. Cuánta incertidumbre de fase admite el efecto

Es el análisis que más limita el artículo. Las hipótesis de E1 comparten fase exacta. Aquí cada hipótesis añade a la fase una perturbación suave `τψ_j`. 14 familias con semillas nuevas (5001), K = 16, σ = 0,2.

| Desviación típica de la fase | KG puntual, fracción del valor alcanzable | Información del campo | Biblioteca | Ventaja de la biblioteca sobre el KG puntual |
|---|---|---|---|---|
| 0° (es E1) | 0,472 (empate al azar) | 0,790 | 0,998 | +0,526 [0,469, 0,581] |
| 5° | 0,919 [0,870, 0,966] | 0,908 | 0,991 | +0,072 [0,021, 0,123] |
| 10° | 0,982 [0,955, 0,998] | 0,950 | 0,994 | +0,012 [−0,004, 0,039] |
| 19° | 0,993 [0,984, 0,999] | 0,879 | 0,996 | +0,003 [0,000, 0,011] |
| 39° | 0,991 [0,978, 1,000] | 0,920 | 0,989 | −0,002 [−0,019, 0,017] |

- Con 5° de incertidumbre la ventaja cae a una séptima parte. Desde 10° no se distingue de cero **con K = 16**. Con K menor el umbral es más alto: ver [E5](08_optica_e5.md).
- Una discontinuidad en 0° es esperable: con fase exacta el KG puntual está empatado y cualquier incertidumbre de fase rompe el empate.
- El punto ciego es por tanto un fenómeno de fase **casi** conocida. H3 no fue un accidente del GP elegido.

## D. Pares de cargas próximas

Par de signos opuestos a distancia `d`, con `d` entre 0,05 y 0,8 y K = 8, 16, 32. Cociente entre cada fórmula de transporte y el coste de la mejor política encontrada.

| Kd | `2πT/K` | Teorema A, `2πT_{w_K}` |
|---|---|---|
| 0,4–0,8 | 2,4–2,7 | 0,20–0,37 |
| 1,6 | 2,0–2,3 | 0,47–0,56 |
| 3,2 | 1,8–2,0 | 0,69–0,75 |
| 6,4 | 1,6 | 0,85–0,89 |
| 12,8 | 1,3–1,4 | 0,94–0,95 |
| 25,6 | 1,2 | 0,98 |

El cociente depende casi solo de `Kd`. La cota del Teorema A nunca supera el coste y se queda a menos del 6 % desde `Kd ≈ 13`. El proxy límite sobrestima el coste al doble o más cuando `Kd ≲ 2`. En ese régimen el coste absoluto es muy pequeño (entre 5·10⁻⁶ y 10⁻³).

## S. Comparador de suavizado

La propuesta pedía un comparador que alisara la fase después de optimizar. Se desenvuelve la fase por mínimos cuadrados, se proyecta a pendiente K y se ajusta la constante. 28 campos, K = 20.

| Política | coste respecto a la de cortes, mediana [mín., máx.] |
|---|---|
| Suavizado sin peso | 12,9 [7,5, 30,7] |
| Suavizado con peso `\|m\|²` | 7,3 [3,0, 17,0] |
| Suavizado con peso y ascenso local | 1,01 [0,93, 1,32] |

- Alisar sin más es entre 3 y 31 veces peor que cortar.
- **Corrección del 23 de diciembre.** La primera versión de esta tabla daba 13,1 y 9,3, es decir, entre 5 y 32 veces. Imponía el límite de pendiente encogiendo la superficie entera, lo que perjudicaba sin razón al comparador. Ahora se proyecta a la superficie admisible más próxima (`experiments/e4_suavizado_justo.py`). La conclusión no cambia.
- **Negativo.** Alisar y después refinar casi iguala a los cortes: peor en más de un 1 % en 13 de 28 campos y mejor en 2. La geometría del transporte da un buen arranque, pero no es imprescindible para calcular la política.
- En esos dos campos la política de cortes no era la mejor. La referencia de E1 podía mejorarse, y la siguiente sección mide cuánto importa.

## E. Sensibilidad de H1 y H2 a una referencia mejor

Se repite la confirmación de E1 (mismas 42 familias, mismas consultas elegidas) y se añade el arranque suavizado a cada solución de la referencia. La pérdida de la referencia baja un 0,3 % de media y un 8 % en la peor familia.

| Contraste | Confirmación | Con referencia mejor |
|---|---|---|
| H1, `transporte_K` frente a biblioteca (< +2 %) | +0,44 % [+0,08; +0,98] | +0,45 % [+0,09; +0,99] |
| H2, `info_campo` frente a biblioteca (> 0) | +3,37 % [+1,50; +5,73] | +3,62 % [+1,64; +6,04] |

Las dos conclusiones se mantienen. La biblioteca conserva el 0,998 del valor alcanzable.

## I. Entropía de los óptimos locales

Reducción esperada de `∫ρ H(arg F(z))` en el GP de E2-A, con las mismas 32 semillas. La covarianza futura de las dos componentes se aproxima como isótropa.

| Método | fracción del mejor valor de un paso |
|---|---|
| Biblioteca | 0,999 [0,998, 1,000] |
| KG puntual | 0,992 [0,980, 0,999] |
| Entropía de los óptimos locales | 0,793 [0,722, 0,858] |
| Máxima varianza | 0,776 [0,726, 0,825] |
| Aleatoria | 0,413 [0,394, 0,431] |

Se comporta como la máxima varianza. Trata igual todas las zonas, tengan o no recompensa en juego. Solo se ha medido el valor de un paso, que es lo que esta adquisición no optimiza.
