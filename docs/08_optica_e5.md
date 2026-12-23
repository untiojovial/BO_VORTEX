# E5. Espejo deformable continuo

Busca una aplicación donde la política tenga que ser, de verdad, una función fija y continua de la posición. Protocolo: [07_protocolo_optica.md](07_protocolo_optica.md), congelado antes de las semillas nuevas. Código: `experiments/e5.py` y `experiments/confirmacion_optica.py`.

## Respuesta corta

El espejo cumple los requisitos que el robot no cumplía. Aun así, **tener en cuenta la topología al elegir las lecturas no aporta nada útil**: +0,03 puntos [−0,18, +0,23] en el caso más favorable. Tenerla en cuenta al decidir la superficie sí aporta: decenas de puntos. Para elegir lecturas basta el KG puntual, que es 60 veces más rápido.

## Por qué es la aplicación adecuada

| Requisito del modelo | Robot | Espejo de lámina continua |
|---|---|---|
| Una sola fase real por posición | No: puede recordar por dónde vino | Sí: es la altura de una superficie |
| Recompensa con primer armónico | R² de 0,33 a 0,67 | Exacta, por interferencia |
| Lectura proyectada | Aproximada | Interferometría normal |
| Vórtices | Puestos a mano | Aparecen solos con centelleo o dispersión |

La parte estática no es nueva: ver Fried y Vaughn (1992) en el [dictamen](01_dictamen_originalidad.md).

## Confirmación

Semillas 5101, 6101 y 7101, commit `0582311`, árbol limpio. Intervalos al 98,75 %. Un punto es un 1 % de `∫ρ|F|`.

| Hipótesis | n | Estimación | Intervalo | Resultado |
|---|---|---|---|---|
| H5. Fase desconocida: biblioteca y KG puntual equivalentes (±2 % del oráculo) | 60 | +0,38 % | [−0,99, +1,69] | Confirmada |
| H6. Fase a 10°, una lectura: biblioteca > KG puntual, fracción del valor alcanzable | 42 | +0,091 (0,21 puntos) | [+0,037, +0,158] | Confirmada |
| H7. Calibrada a 10°, hasta 16 lecturas: biblioteca > KG puntual | 140 | +0,03 puntos | [−0,18, +0,23] | **No confirmada** |
| H8. Calibrada a 10°: biblioteca > barrido con dos cuadraturas | 140 | +0,49 puntos | [+0,20, +0,80] | Confirmada |

Aplicación de las reglas fijadas:

- **Relevancia práctica descartada.** El extremo superior de H7 queda por debajo de 1 punto. La adquisición acoplada no se recomienda en esta aplicación.
- H5 confirmada: el resumen del manuscrito dice que con fase desconocida el acoplamiento no ayuda a elegir lecturas.
- H6 confirmada: la frase de E4 «desde 10° no se distingue de cero» queda limitada a K = 16.

Secundarias, sin contraste:

- KG puntual frente a barrido: +0,46 puntos [+0,16, +0,75] en C, y +2,9 % del oráculo [+0,8, +5,1] en O.
- KG puntual frente a máxima varianza en C: −0,07 puntos [−0,79, +0,36]. Una regla trivial basta con fase bien conocida.
- En el espejo de actuadores, biblioteca menos KG puntual: +0,1 % del oráculo [−1,3, +1,5] en O, y +0,01 puntos [−0,22, +0,23] en C.
- Segundos por decisión en C: biblioteca 0,83, KG puntual 0,014.
- Lo recuperable en C, del punto de partida al oráculo, son 3,9 puntos.

**El piloto engañaba.** Con 12 campos sugería +0,50 puntos en H7. Es la segunda vez que ocurre, después de H4.

Lectura conjunta de H6 y H7: la ventaja existe en la primera decisión y se pierde al encadenar lecturas. Una explicación posible es que ambas reglas acaban midiendo las mismas zonas. No se ha comprobado.

## Cómo se decide la superficie importa mucho más que qué se mide

Exploratorio (parte D). 24 campos conocidos sin error. Rendimiento en % de `∫ρ|F|`.

| Superficie | `Kℓ` = 1,5 | `Kℓ` = 3 | `Kℓ` = 6 |
|---|---|---|---|
| Plana | 34,9 | 34,9 | 34,9 |
| Mínimos cuadrados | 50,5 | 51,3 | 51,4 |
| Mínimos cuadrados con peso | 62,6 | 64,1 | 64,3 |
| Cortes del transporte, sin refinar | 53,5 | 92,2 | 97,0 |
| Optimizador acoplado | 87,8 | 94,8 | 97,3 |

- Tener en cuenta los defectos **al decidir** vale entre 25 y 33 puntos frente a mínimos cuadrados con peso.
- Los cortes del transporte bastan con `Kℓ ≥ 3` y fallan con `Kℓ = 1,5`, donde los tubos se solapan. Es la misma frontera `Kd` de E4.
- En el espejo de actuadores, sin límite de Lipschitz, el orden es el mismo: 56,0, 60,5 y 63,4 frente a 80,0, 88,2 y 94,6.
- Mínimos cuadrados es el reconstructor clásico, no el mejor de la óptica adaptativa. Los reconstructores con cortes existen desde 1992 y no se han implementado aquí.

## Cuánta incertidumbre de fase se admite

Exploratorio (parte T piloto, semilla 61, y E4). Ventaja de la biblioteca sobre el KG puntual, como fracción del valor alcanzable con una lectura:

| Fase | K = 4 | K = 8 | K = 16 |
|---|---|---|---|
| 5° | +0,225 | +0,209 | +0,072 |
| 10° | +0,171 | +0,106 | +0,012 |
| 19° | +0,061 | +0,037 | +0,003 |
| 39° | +0,011 | −0,008 | −0,002 |

No hay un ángulo universal. La ventaja se apaga cuando la pérdida por error de fase, `δ²/2`, llega a cerca de la mitad del coste topológico relativo `C/P`. Es una regla empírica sacada de estos 15 puntos.

En términos absolutos es pequeña: entre 0,2 y 0,35 puntos de rendimiento con una lectura para K = 4 y 8 y fase de 5° a 10°.

## Limitaciones

- El protocolo cita un coste topológico del 2 % al 20 %. Ese rango viene de un sondeo con `Kℓ` de 1 a 8. En las celdas confirmadas de O (`Kℓ` = 1,5, 3 y 6) el oráculo pierde el 12 %, el 5 % y el 3 %.
- Simulación. No hay banco óptico ni un espejo comercial concreto.
- El modelo del posterior es el que genera los campos.
- Un empate de la biblioteca no prueba que el KG acoplado exacto empate, porque la biblioteca es una cota inferior.
- H6–H8 se refieren a la celda de 10°, elegida por ser la más favorable en el piloto.
