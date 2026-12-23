# Cuando el óptimo de cada punto ya se conoce

*When the Pointwise Optimum Is Known: Bayesian Experimental Design for Lipschitz Policies with Topological Defects*

**Eduardo Pérez González.** Borrador breve del 22 de diciembre de 2026. Solo incluye afirmaciones que han superado la auditoría o la confirmación. Falta revisión externa de las pruebas.

## Resumen

Una política de orientación debe ser una función Lipschitz de la posición. Si la orientación ideal da una vuelta alrededor de un punto, ninguna política continua la sigue en todas partes. Mostramos que una consulta puede tener valor aunque se conozca con certeza el óptimo de cada posición: informa de dónde cuesta menos apartarse de él. El gradiente de conocimiento integrado por posiciones asigna a esa consulta valor cero. Damos una cota inferior del coste de continuidad válida para toda pendiente máxima K, expresada como un transporte óptimo entre defectos, y probamos que es exacta en primer orden cuando K crece. En problemas sintéticos con fase conocida, maximizar la información sobre el campo deja un 3,4 % más de riesgo que tener en cuenta la política. El efecto exige conocer la fase casi con exactitud: en un análisis exploratorio, con 5° de incertidumbre ya es pequeño y desde 10° no se distingue de cero. En un proceso gaussiano genérico es despreciable. El coste es propio de las políticas sin memoria: un controlador que recuerda su orientación lo elimina casi por completo.

## 1. Planteamiento

Contexto `z` en el disco unidad con densidad `ρ`, acción angular `a`, recompensa `Re(F(z)e^{-ika})` y lecturas con ruido normal. Se entrega una sola función `a(z)` con constante de Lipschitz `L`. Con `u = ka`, `K = kL` y media posterior `m`, el valor desplegable es

`V_K(m) = ∫ρ|m| − C_K(m)`, con `C_K(m) = inf_{Lip(u)≤K} ∫ρ|m|(1 − cos(u − arg m))`.

El valor de información de un paso es `E V_K(m') − V_K(m)`. Formalmente es la adquisición de optimización de integrales de Toscano-Palmerin y Frazier en un espacio de políticas. La adquisición condicional de ConBO coincide con él solo si no hay restricción entre contextos.

## 2. Una consulta con valor y ganancia puntual nula

Sea `F_s(z) = z[1 + sη tanh(bx)]`, con `s = ±1` equiprobable y `ρ = 1/π`. La orientación óptima es `arg z` en ambos mundos, luego toda consulta tiene ganancia puntual cero.

**Proposición 1.** Sin información sobre `s`, toda política tiene pérdida al menos `B_K = K⁻¹(1 − 2/K + 2K⁻² log(1+K))`. Después de una lectura en `z = 1`, una política explícita tiene pérdida esperada a lo sumo `A_K`.

Con `K = 16`, `b = 20`, `η = 0,99`, `σ = 0,25` resulta `B_K = 0,05607` y `A_K = 0,00171`. Si se añade una tarea independiente de peso 0,001 en la que sí hay ganancia puntual, la adquisición puntual la elige siempre, y la reducción garantizada de pérdida es del 95,2 %. Es un caso construido: con peso 0,01 baja al 78,9 %, y con peso 0,1 consultar el disco solo conviene en el 11 % de las configuraciones de E0.

## 3. El coste de continuidad es un transporte

Sean `z_i` los ceros simples de `m`, con grados `q_i`. `T_w` es el coste mínimo de unir ceros de signo opuesto o llevarlos al borde, con peso `w` por unidad de longitud.

**Teorema A.** Para todo `K > 0`, `C_K(m) ≥ 2πT_{w_K}(m)`, con `w_K = ρ|m|/(K + |∇arg m|)`.

**Teorema B.** Si `m ∈ C¹` no se anula en el borde y tiene un número finito de ceros simples, `K C_K(m) → 2πT_{ρ|m|}(m)`.

Las pruebas están en [02_pruebas.md](02_pruebas.md). La estructura de conexión mínima, la constante 2π y la dualidad con borde colapsado son de Brezis, Mironescu y Ponce; el Teorema A es una versión con peso de una de sus desigualdades. De ellos es también la rama de la fase fuera de una conexión mínima. Lo que añade la cota superior es la constante de Lipschitz: restringe la fase fuera de un tubo de semianchura `(1+ε)π/K` alrededor de los cortes y aplica una vez la extensión de McShane.

En 8 campos con 1 a 5 defectos, la distancia relativa mediana entre la cota inferior y la mejor política encontrada baja del 23 % en `K = 8` al 1,6 % en `K = 64`.

## 4. Cálculo

Al levantar la acción a una fase real, el problema discreto se resuelve globalmente por corte mínimo. Para la adquisición usamos una **biblioteca de políticas** admisibles: sobre ella el valor desplegable es un máximo de funcionales lineales de la media, y el valor de información se calcula como en el gradiente de conocimiento clásico. Los cortes del transporte generan la biblioteca y el Teorema A acota el error.

## 5. Experimentos confirmatorios

Hipótesis, tamaños y reglas se fijaron antes de usar las semillas ([protocolo](04_protocolo_confirmacion.md)). Intervalos al 98,75 %.

| Hipótesis | Estimación | Intervalo | Resultado |
|---|---|---|---|
| H1. Transporte con `w_K` no peor que la biblioteca en más del 2 % de riesgo (E1, n = 42) | +0,44 % | [+0,08, +0,98] | Confirmada |
| H2. Informarse sobre el campo da más riesgo que la biblioteca (E1, n = 42) | +3,4 % | [+1,5, +5,7] | Confirmada |
| H3. En un GP genérico el KG puntual logra más del 95 % del mejor valor de un paso (E2-A, n = 32) | 99,2 % | [97,4, 100,0] | Confirmada |
| H4. La biblioteca supera al KG puntual tras cinco consultas (E2-B, n = 64) | +0,005 | [−0,007, +0,018] | **No confirmada** |

- **Fase conocida (E1).** Fracción del valor alcanzable: biblioteca 0,998, transporte límite 0,970, transporte con `w_K` 0,955, información del campo 0,794, máxima varianza 0,707, KG puntual con empate al azar 0,459.
- **Tiempo.** El transporte tarda 2,9 s por decisión frente a 1,5 s de la biblioteca en E1, y 0,35 s frente a 1,10 s en E2-A. No se cumple la regla para afirmar una ventaja de cálculo.
- **Primer armónico (E3).** En una recompensa de holgura geométrica, el R² reservado mediano va de 0,33 a 0,67, por debajo del umbral 0,9.
- **Memoria (E3).** Con el mismo límite de giro por unidad de recorrido, la pérdida relativa es 0,0273 sin memoria, 0,0110 con dos ramas e histéresis y 0,0004 con memoria.

### Análisis exploratorios posteriores

No son contrastes. Detalle en [06_exploratorio_e4.md](06_exploratorio_e4.md).

- **Régimen.** Al añadir incertidumbre a la fase de las hipótesis, el KG puntual pasa de lograr el 47 % del valor alcanzable (0°) al 92 % (5°), al 98 % (10°) y al 99 % (19° o más). La biblioteca queda siempre por encima del 98 %.
- **Pares próximos.** La precisión del transporte depende casi solo de `Kd`. El Teorema A queda a menos del 6 % desde `Kd ≈ 13`; `2πT/K` dobla el coste real cuando `Kd ≲ 2`.
- **Suavizado.** Alisar la fase cuesta entre 5 y 32 veces más que cortar. Alisar y luego refinar casi iguala a los cortes (mediana 1,01), así que el transporte no es imprescindible para calcular la política.
- **Referencia mejor.** Al reforzar la referencia de E1 con otros arranques, H1 y H2 se mantienen (+0,45 % y +3,62 %).
- **Entropía de los óptimos locales.** Logra el 79 % del mejor valor de un paso en el GP, frente al 99 % del KG puntual.

## 6. Qué no se afirma

- Ninguna mejora en robots. La interpretación aplicada queda **retirada** según el criterio fijado. Podría recuperarse donde una función fija de la posición sea un requisito real, por ejemplo una tabla precalculada y certificada.
- Ninguna ventaja general del método con cinco consultas ni con fase desconocida, aunque solo lo sea en unos 10°.
- Ninguna ventaja de cálculo del transporte sobre el optimizador acoplado.
- Ninguna adquisición nueva. Lo específico es la clase de políticas y su coste topológico.
- Ninguna convergencia gamma ni resultado para dominios con agujeros o ceros múltiples.

## 7. Limitaciones

Los campos de E1 son sintéticos y tienen fase exacta, que es el caso favorable y, según E4, casi el único. La referencia es una biblioteca grande, no un óptimo certificado; el hueco mediano frente a la cota inferior es del 5,5 % en la media previa. La biblioteca y la referencia comparten arquitectura. Las distancias numéricas tienen un error de un 0,5 %. En E2-B con segundo armónico, el oráculo solo optimiza el primero.

## Conclusión editorial

El resultado sostiene un artículo breve sobre un punto ciego de las adquisiciones por contexto, con dos teoremas auxiliares, un experimento controlado y una delimitación clara de cuándo deja de importar. No sostiene el artículo aplicado ni el computacional. Para una versión más ambiciosa hace falta una aplicación donde el contrato sin memoria sea obligatorio y la fase se conozca mucho mejor que la amplitud.
