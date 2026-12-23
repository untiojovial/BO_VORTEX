# E7. La ley de pérdida en configuraciones nuevas

Protocolo: [11_protocolo_ley.md](11_protocolo_ley.md), congelado antes de las semillas nuevas. Código: `experiments/e7.py`, `experiments/ajuste_ley.py` y `experiments/confirmacion_ley.py`.

## Respuesta corta

Una ley con dos constantes predice cuánto rendimiento pierde un espejo continuo en configuraciones que no se usaron para ajustarla:

`−log(1 − P) = 1,215·d·T + 0,0779·d/r0`

`P` es la pérdida de amplitud, `d` el paso entre actuadores y `T` el coste de los cortes. **Medir la longitud de los cortes predice mejor que contar vórtices.** No se demuestra que ponderar esa longitud por la amplitud mejore la predicción.

## Confirmación

Semilla base 9501, n = 40, commit `311d12a`. El árbol figura como modificado porque se estaba escribiendo `verifica_manuscrito.py`; ningún archivo del cálculo cambió. D/r0 = 5, 10 y 16; Rytov 0,4 y 0,8; paso/r0 de 0,375 a 1,5; 400 superficies. Intervalos al 98,33 %.

| Hipótesis | Estimación | Intervalo | Resultado |
|---|---|---|---|
| H13. RMSE de la ley con T < 0,02 | 0,0168 | [0,0150, 0,0188] | Confirmada |
| H14. RMSE de contar vórtices − RMSE con T > 0 | +0,0144 | [+0,0110, +0,0181] | Confirmada |
| H15. RMSE de longitud sin peso − RMSE con T > 0 | +0,0013 | [−0,0002, +0,0028] | **No confirmada** |

| Descriptor | RMSE | R² global | R² dentro de celda |
|---|---|---|---|
| T, corte con peso de amplitud | 0,0168 | 0,943 | 0,55 |
| T₁, longitud de corte sin peso | 0,0181 | 0,934 | 0,47 |
| √N, número de vórtices | 0,0312 | 0,803 | −0,57 |

## Cómo leerlo

- **El R² global engaña.** Con turbulencia, paso y D/r0 fijos, la ley explica el 55 % de la variación entre campos, no el 94 %.
- **Contar se traslada mal.** Con la ley congelada, el signo del error cambia con la configuración.
- **Parte de ese fallo es de la forma de la ley, no del recuento.** Comprobación posterior, pensada al ver la figura 5c (`experiments/rival_recuento.py`). Con cinco constantes libres ajustadas en E6, el recuento baja a un RMSE de 0,0217 en E7 y explica el 24 % dentro de celda. Sigue por detrás de la longitud con peso y dos constantes: +0,0048 [+0,0027, +0,0069] al 95 %.
- **El peso no se aprecia.** Es la consecuencia fijada para H15. El peso `ρ|m|` del Teorema B es exacto en el límite, pero aquí la mejora de predicción no se distingue de cero.
- **Fuera de rango.** Con paso/r0 = 2,4 el sesgo es casi nulo (−0,001), pero el RMSE sube a 0,038. No se recomienda usarla ahí.

## Corrección a H12

H12 se confirmó con R² de 0,944 y 0,947. Esa cifra sola daba una impresión demasiado favorable. Con el mismo ajuste en el piloto, **contar vórtices ya da 0,88 y 0,91**. La diferencia aparece al cambiar de configuración, que es lo que mide E7. El manuscrito lo dice ahora.

## Límites

- La forma de la ley se eligió mirando E6. Las constantes son de este simulador, este espejo y una cámara de cuatro píxeles por actuador.
- El segundo término, `d/r0`, es empírico. Para un frente de Kolmogorov sin vórtices se esperaría un exponente 5/3; en E6, con la forma lineal, el mejor exponente libre fue 0,7–0,8. No tenemos explicación.
- `T` se mide sobre aristas horizontales y verticales, así que `α` no comprueba la constante del Teorema B.
- El protocolo dice «300 campos y pasos» al describir el ajuste. Son 300 campos y 600 superficies. No se ha tocado el texto congelado.
