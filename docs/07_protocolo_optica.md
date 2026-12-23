# Segundo protocolo: espejo deformable continuo (E5)

Fijado el 23 de diciembre de 2026 **antes** de ejecutar las semillas nuevas. Es una familia de contrastes distinta de H1–H4, que no se reabre. Los pilotos usaron las semillas base 51 (O), 61 (T) y 71 (C). La confirmación usa 5101, 6101 y 7101.

## Por qué esta aplicación

La interpretación robótica se retiró porque el primer armónico no describía la recompensa y porque un controlador con memoria eliminaba el coste. Un espejo de lámina continua no tiene ninguno de los dos defectos:

- La superficie es una altura real, única en cada punto. La fase `u = 4π·altura/λ` no puede enrollarse y no hay rama que recordar.
- La interferencia lineal da `y = Re(F e^{-iu}) + ruido`. No hay armónicos superiores.
- Los ceros de `F` aparecen solos en campos con dispersión o centelleo fuerte.

La parte estática es conocida en óptica adaptativa: Fried y Vaughn (1992) ya colocaban los cortes por líneas de mínima intensidad. Lo que se prueba aquí es la **elección de lecturas**.

El número que manda es `Kℓ`, pendiente máxima por escala de correlación. E2 usó `Kℓ = 6` con campos de unos dos defectos y un coste topológico del 0,03 %. Aquí el coste va del 2 % al 20 %.

## Partes

| Parte | Campo | Lecturas | Celdas |
|---|---|---|---|
| O | *speckle*, fase y amplitud desconocidas | 32 secuenciales; se evalúa tras 8, 16, 24 y 32 | `Kℓ` = 1,5, 3, 6 |
| T | hipótesis de E4 con fase incierta | una, valor esperado bajo el modelo | K = 4, 8; fase 10° (`τ` = 0,2) |
| C | `F₀(1 + a + ib)`, `F₀` conocido, `a` al 50 %, `b` a 10° | 16 secuenciales; tras 4, 8 y 16 | `Kℓ` = 1,5, 3 |

Despliegue en dos modelos de hardware: lámina K-Lipschitz, y espejo con actuadores de influencia gaussiana (acoplamiento 0,15, paso `2π/K`) sin límite de Lipschitz. La adquisición solo conoce el primero.

La celda de 10° en C y T se eligió **porque el piloto la señalaba como la más favorable**. Las conclusiones de H6–H8 valen para esa celda.

## Hipótesis

Unidad: el campo (semilla), promediando celdas y cortes. Bootstrap de 10 000 réplicas al 98,75 %, Bonferroni para cuatro contrastes. Un «punto» es un 1 % de `∫ρ|F|`.

- **H5 (O, equivalencia).** La diferencia entre biblioteca y KG puntual en la lámina queda dentro de ±2 % del oráculo. Contraria al interés del artículo. n = 60 (48 para potencia 0,9).
- **H6 (T).** Con fase a 10° y K = 4 y 8, la biblioteca supera al KG puntual en fracción del valor alcanzable. n = 42 (23 para potencia 0,9).
- **H7 (C).** En óptica calibrada la biblioteca supera al KG puntual. Media de los dos modelos de hardware. n = 140 (132 para potencia 0,9 con el efecto del piloto, 0,50 puntos).
- **H8 (C).** La biblioteca supera al barrido uniforme con dos cuadraturas. n = 140.

## Reglas de decisión

- **Relevancia práctica.** La adquisición acoplada se recomienda para esta aplicación solo si H7 se confirma **y** su estimación es de al menos 1 punto. Si el extremo superior es menor que 1 punto, la relevancia queda descartada.
- Si H5 se confirma, el resumen del manuscrito dirá que con fase desconocida el acoplamiento no ayuda a elegir lecturas ni siquiera con coste topológico alto.
- Si H6 se confirma, se corrige la frase de E4 «desde 10° no se distingue de cero», que solo se había medido con K = 16.
- Si H6 no se confirma, esa frase se mantiene.

## Secundarias, sin contraste

KG puntual frente a rejilla y a máxima varianza, resultados por hardware, segundos por decisión, y la parte D (despliegue con campo conocido).

## Limitaciones conocidas

- Es una simulación. No hay datos de un banco óptico ni especificaciones de un espejo concreto.
- El modelo del posterior coincide con el que genera los campos. Es el caso favorable a todas las adquisiciones.
- `a` gaussiana permite que la amplitud cambie de signo en un 2 % de los puntos.
- La biblioteca es una cota inferior del KG acoplado. Un empate no prueba que el KG exacto empate.
