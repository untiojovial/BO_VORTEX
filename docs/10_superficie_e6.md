# E6. Decidir la superficie con turbulencia

Protocolo: [09_protocolo_superficie.md](09_protocolo_superficie.md), congelado antes de las semillas nuevas. Código: `src/bovortex/turbulence.py`, `src/bovortex/reconstruct.py`, `experiments/e6.py` y `experiments/confirmacion_superficie.py`.

## Respuesta corta

Con centelleo fuerte, colocar los cortes por transporte rinde **3,3 puntos más** que el mejor corte de la familia LSPV. Pero **no hace falta la topología para conseguirlo**: 20 iteraciones de ascenso desde mínimos cuadrados ponderados, sin detectar ningún vórtice, igualan a los cortes. El rendimiento perdido crece en línea recta con el coste de transporte, aunque **contar vórtices ya predice casi igual de bien** dentro de esta configuración (R² de 0,88 y 0,91). La ley se pone a prueba en configuraciones nuevas en [E7](12_ley_e7.md).

## Confirmación

Semilla base 9101, n = 60, commit `b9ab9c6`, árbol limpio. Intervalos al 98,75 %. Un punto es 0,01 de rendimiento.

| Hipótesis | Estimación | Intervalo | Resultado |
|---|---|---|---|
| H9. Cortes de transporte con `w_K` − envolvente LSPV | +3,30 | [+2,87, +3,74] | Confirmada; relevante (≥ 1 punto) |
| H10. Con ascenso, partir de los cortes − partir de mínimos cuadrados ponderados | +0,84 | [+0,64, +1,05] | Confirmada |
| H11. Peso `w_K` − peso de irradiancia | +0,24 | [+0,16, +0,31] | Confirmada; **irrelevante** (< 0,5 puntos) |
| H12. La recta del piloto predice campos nuevos | R² = 0,944 y 0,947 | mínimo [0,923, 0,957] | Confirmada (> 0,8) |

Por nivel de Rytov (estimación e intervalo):

| Rytov | H9 | H10 | H11 |
|---|---|---|---|
| 0,3 | +0,21 [+0,05, +0,49] | +0,02 [−0,01, +0,06] | +0,05 [+0,01, +0,10] |
| 0,6 | +4,23 [+3,44, +5,00] | +1,05 [+0,68, +1,45] | +0,29 [+0,11, +0,49] |
| 1,0 | +5,45 [+4,77, +6,16] | +1,46 [+1,07, +1,91] | +0,37 [+0,21, +0,55] |

## Rendimiento medio (%)

| Método | Rytov 0,3 | 0,6 | 1,0 |
|---|---|---|---|
| Mínimos cuadrados | 60,0 | 15,7 | 8,2 |
| Mínimos cuadrados ponderados | 75,6 | 24,8 | 13,4 |
| LSPV+7 | 85,1 | 66,7 | 58,4 |
| LSPV+7, ajuste ponderado al espejo | 86,1 | 69,0 | 60,9 |
| Envolvente LSPV+32 | 86,3 | 70,4 | 62,5 |
| Cortes de transporte, peso de irradiancia | 86,5 | 74,3 | 67,5 |
| Cortes de transporte, `w_K` | 86,5 | 74,6 | 67,9 |
| Mínimos cuadrados ponderados + ascenso | 86,6 | 74,4 | 67,8 |
| Envolvente LSPV + ascenso | 86,6 | 73,6 | 66,5 |
| Cortes de transporte + ascenso | 86,7 | 75,5 | 69,3 |
| Mejor óptimo local de tres arranques | 86,7 | 75,6 | 69,4 |

## Cómo leerlo

- **La mejora de H9 no es de este trabajo.** De los 3,30 puntos, 3,06 los da el flujo de coste mínimo (Costantini, 1998) con el peso de irradiancia que ya se usaba. El peso del Teorema A añade 0,24.
- **El rival fácil empata.** Mínimos cuadrados ponderados + ascenso − cortes con `w_K` = −0,06 [−0,25, +0,12]. No detecta vórtices ni resuelve un flujo.
- **La topología ayuda como punto de partida.** Con el mismo ascenso, empezar en los cortes suma 0,84 puntos, o 1,46 con Rytov 1,0. Desde ahí queda 0,12 hasta el mejor óptimo local encontrado, que no es un óptimo global certificado.
- **Con Rytov 0,3 casi todo da igual**, salvo no usar mínimos cuadrados.
- **La ley tiene pendiente cercana a la teórica.** El Teorema B con `K = 2π/paso` predice 0,225 y 0,1125; el ajuste del piloto da 0,233 y 0,135. Es una analogía, no un corolario: el espejo de actuadores no tiene un límite de Lipschitz exacto y `T` se mide sobre aristas horizontales y verticales, que alargan los cortes oblicuos.

## Sensibilidades, sin contraste

| Configuración | H9 | H10 | R² de la recta congelada |
|---|---|---|---|
| Malla de 1024 puntos, n = 12, Rytov 0,3 y 0,6 | +1,80 [+0,68, +3,13] | +0,34 [−0,01, +0,85] | 0,91 y 0,90 |
| D/r0 = 12, n = 24, Rytov 0,3 y 0,6 | +3,46 [+2,57, +4,47] | +0,81 [+0,45, +1,22] | **0,71 y 0,83** |

- En la confirmación, la media de Rytov 0,3 y 0,6 es +2,22. La malla fina es compatible con ese valor.
- **La recta no se traslada a otro D/r0.** Con D/r0 = 12 subestima la pérdida en 0,020 y 0,011. Falla sobre todo la ordenada, que recoge el error de ajuste sin vórtices y depende de paso/r0. La ley con dos constantes de [E7](12_ley_e7.md) corrige este fallo.
- En la confirmación el sesgo de la recta salió 0,0000 en ambos pasos, demasiado redondo. Se comprobó que no hay campos compartidos con el piloto y se hizo una réplica posterior (semilla 9401, n = 24): −0,0044 ± 0,0019 y −0,0004 ± 0,0009. Era casualidad.

## Errores corregidos

- **Dominio estrecho.** Con 2,4 radios la energía que sale vuelve a entrar. Se detectó antes de fijar el protocolo. El piloto inválido se conserva en `e6_piloto_dominio_estrecho.json` y hay una prueba que vigila la intensidad media.
- **Pistón.** El ajuste al espejo penalizaba la fase media. Un desfase constante de los cortes les quitaba medio punto. Se resta la media ponderada antes de ajustar.
- **Pantallas de fase.** El espectro de Kolmogorov se subestimaba en las frecuencias bajas. Se corrige con la media de cada celda.

## Límites

- El artículo de LSPV+7 no se ha podido leer: el repositorio de AFIT exige una comprobación de navegador. La envolvente cubre cualquier regla que elija entre 32 desplazamientos, no otras variantes del método.
- Un solo fotograma, sensor ideal de campo, sin bucle cerrado, retardo ni límites de los actuadores.
- Los tiempos (65–90 ms por superficie) son de Python sin optimizar y no separan a los métodos.
