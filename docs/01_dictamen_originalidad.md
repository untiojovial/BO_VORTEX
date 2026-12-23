# Dictamen de originalidad

Búsqueda dirigida, 22 de diciembre de 2026. No es exhaustiva: «no encontrado» no significa «no existe».

## Resumen

| Contribución propuesta | Dictamen |
|---|---|
| Mapas al círculo con defectos, conexión mínima, constante 2π y dualidad con borde colapsado | **Conocido** (Brezis, Mironescu y Ponce). Atribuir. |
| Cortes que unen residuos con coste de emparejamiento | **Conocido** en desenvolvimiento de fase. |
| KG para un objetivo que es una integral sobre contextos | **Conocido.** Precedente que faltaba en la lista (BQO). |
| Diseño de experimentos para elegir una política con restricciones | **Conocido** en econometría. Precedente que faltaba en la lista. |
| Límite `K C_K → 2πT` con cota dura de pendiente y coste `1−cos` | No encontrado. La cota inferior sale de la línea anterior; la superior tiene una prueba corta con técnicas estándar. |
| Cota `C_K ≥ 2πT_{w_K}` para todo K | No encontrada, pero es una versión con peso de una desigualdad conocida. Es el resultado más útil en la práctica. |
| Valor de información positivo con óptimo puntual conocido en todo el dominio, por obstrucción topológica | No encontrado en esta forma. Es la idea más defendible del artículo. |
| Cortes por flujo de coste mínimo para un espejo deformable (E6) | Algoritmo **conocido**. Lo añadido es el peso `w_K`, que vale 0,24 puntos, y una ley empírica de pérdida ([E7](12_ley_e7.md)), no encontrada en una búsqueda corta. |
| Ventaja de cálculo del proxy de transporte | No es cuestión de prioridad; los experimentos no la apoyan. |

**Recomendación.** Presentar un resultado estadístico breve con dos teoremas auxiliares, no una teoría nueva de conexiones mínimas. El título no debe sugerir la primera unión de topología y optimización bayesiana.

## Precedentes de optimización bayesiana

**Pearce, Klaise y Groves, ConBO ([2002.09996](https://arxiv.org/abs/2002.09996)).** Leído el planteamiento, la adquisición y el Teorema 1. Su recompensa es `∫E[f(s,π(s))]P[s]ds`, la recomendación es `argmax_x μ(s,x)` en cada estado y la adquisición integra el KG de cada estado. El Teorema 1 afirma que maximizarla equivale a maximizar el valor de información del incremento de recompensa de la política. Es correcto para políticas **sin restricción entre estados**. Con acoplamiento, la adquisición deja de ser el valor de información, y el ejemplo de la sección 2 lo muestra en su forma extrema. Hay que decirlo así: no es un error de ConBO, es otro espacio de decisiones.

**Toscano-Palmerin y Frazier, BQO ([1803.08661](https://arxiv.org/abs/1803.08661)).** *No estaba en la lista.* Maximiza `G(x)=∫F(x,w)p(w)dw` consultando pares `(x,w)` y elige por valor de información de un paso. Si `x` es la política completa y `w` el contexto, `α_K` **es** esa adquisición en un espacio de funciones. La fórmula de la sección 5 no puede reclamarse como adquisición nueva. Lo específico es el conjunto admisible y el cálculo de su máximo.

**Higbee, Experimental Design for Policy Choice ([2609.10971](https://arxiv.org/abs/2609.10971)).** *No estaba en la lista.* Diseña un segundo experimento para elegir una política que maximiza bienestar esperado con restricciones, y defiende que no todos los parámetros importan igual para decidir. Es el mismo principio general en dimensión finita. No aparece el caso en que el óptimo sin restricciones ya se conoce.

**Kato y colaboradores ([2401.03756](https://arxiv.org/abs/2401.03756)).** Diseño adaptativo para aprender una política dentro de una clase fijada, con garantías minimax y complejidad de Natarajan. Citar como trabajo sobre clases restringidas.

**Pinsler y colaboradores, FCPS ([1904.11761](https://arxiv.org/abs/1904.11761)).** Factoriza contextos y adapta búsqueda por entropía integrada sobre contextos. Sin restricción entre contextos.

**Shiraishi y colaboradores, BO topológica con diagramas de persistencia ([1902.09722](https://arxiv.org/abs/1902.09722)).** Usa topología como descriptor de datos. No se solapa, pero el nombre ya está ocupado.

**Optimización bayesiana en espacios de funciones** (por ejemplo [2610.07417](https://arxiv.org/abs/2610.07417)). La variable de decisión es una función. Conviene citarlo.

## Precedentes en óptica adaptativa

La búsqueda se amplió al elegir la aplicación de [E5](08_optica_e5.md). **Faltaban en la lista de la propuesta.**

**Fried y Vaughn, *Branch cuts in the phase function* ([Applied Optics 31, 2865, 1992](https://data.zhenzhi.com/details/1/985588386)).** Solo se ha leído el resumen. Los ceros de intensidad obligan a cortes de 2π; los cortes se pueden colocar por líneas de mínima intensidad para reducir el error, inevitable, de un espejo deformable. **Es la idea estática de «cortes por donde la recompensa es pequeña», con 34 años de antelación.** Hay que atribuírsela. Un trabajo posterior, [Pellizzari, tesis AFIT, 2010](https://apps.dtic.mil/sti/pdfs/ADA504578.pdf), elige los cortes minimizando la irradiancia adyacente (leído solo a través del extracto del buscador).

*Qué queda.* No se ha visto en esos resúmenes la constante exacta `2πT/K` con límite de pendiente, la cota a K finito ni la elección de lecturas.

**Venema y Schmidt, *Optical phase unwrapping in the presence of branch points* ([Optics Express 16, 6985, 2008](https://doi.org/10.1364/oe.16.006985)); Steinbock, Hyde y Schmidt, LSPV+7 ([Applied Optics 53, 3821, 2014](https://doi.org/10.1364/ao.53.003821)).** Solo se han leído los resúmenes. Suman a los mínimos cuadrados el valor principal del resto, prueban varios desplazamientos y eligen el de menor longitud de corte. El segundo está pensado para espejos de lámina continua. Son los rivales de [E6](10_superficie_e6.md).

**Roggemann y Koivunen ([JOSA A 17, 911, 2000](https://doi.org/10.1364/josaa.17.000911)).** Solo el resumen. Calculan las órdenes del espejo a partir de las intensidades **sin detectar puntos de ramificación**. Es el precedente de la observación de E6 de que un ascenso directo hace casi innecesaria la topología.

**Costantini, desenvolvimiento por flujo en redes ([IEEE TGRS 36, 813, 1998](https://doi.org/10.1109/36.673674)); Buckland, Huntley y Turner, emparejamiento de coste mínimo ([Applied Optics 34, 5100, 1995](https://doi.org/10.1364/ao.34.005100)).** El algoritmo de cortes de E6 es el de Costantini con otro peso. No se ha encontrado su uso con peso de irradiancia para un espejo deformable, pero la búsqueda fue corta y no se reclama.

**Wu y colaboradores, sub-THz ([2612.11399](https://arxiv.org/abs/2612.11399)).** Optimización bayesiana de 15 coeficientes de un perfil de fase a partir de la potencia recibida. Es corrección de fase con BO, pero modela la potencia como caja negra. No trata singularidades ni límite de pendiente.

## Precedentes de análisis

**Brezis, Mironescu y Ponce, *W^{1,1}-maps with values into S¹* ([Contemp. Math. 368, 2005](https://sites.math.rutgers.edu/~brezis/PUBlications/184book.pdf)).** Leídos la introducción, los enunciados y la sección 5; el resto, por búsqueda de términos. Contiene más de lo que suponía la propuesta:

- Teorema 1 y 1': la energía relajada excede a `∫|∇g|` en `2πL(g)`. La versión 1' es para dominios planos acotados y simplemente conexos.
- Teorema 3': en esos dominios, `L(g) = (1/2π) max ⟨T(g),ζ⟩` con `ζ = 0` en el borde y `|∇ζ| ≤ 1`, igual al ínfimo de emparejamientos con la semimétrica `min{|x−y|, d(x,∂Ω)+d(y,∂Ω)}`. Es la dualidad de la sección 4 **con el borde colapsado incluido**, sin peso.
- Teorema 2: `2πL(g)` es la distancia L¹ del campo `g∧∇g` a los gradientes.

*Consecuencia para el Teorema A.* La identidad `(1−cos δ)(∇u−∇θ) = ∇(u−sen δ) − ∇θ` convierte el integrando en «gradiente menos `g∧∇g`». La cota inferior es entonces la desigualdad fácil del Teorema 2 con peso, aplicada a `ψ = u − sen δ`. Debe presentarse como corolario de esa línea. Lo añadido es la identidad y la elección del peso `w_K`, que da una cota sin error para todo K.

*Consecuencia para el Teorema B.* En el texto, «Lipschitz» solo aparece en la clase de funciones test y en los conjuntos de salto. No hay constante de Lipschitz prescrita, coste `1−cos` ni velocidad en K. Sus aproximaciones regulares convergen en casi todo punto y no controlan la pendiente. **No se ha encontrado una reducción directa que dé la cota superior.** 

**Los mismos autores, *Complements to the paper…* ([HAL hal-00747667](https://hal.science/hal-00747667), notas de 2004).** Es el texto que el artículo cita como [BMP]. Leídos los apéndices A y B; el resto, por búsqueda de términos y lectura de los pasajes de aproximación.

- La prueba del Teorema 1' (apéndice B) toma una conexión mínima `C`, observa que el grado es nulo en todo lazo de `Ω\C` y obtiene una rama regular de la fase con salto 2π a través de cada segmento. **Es el paso 2 de nuestro Teorema B** en el caso sin peso. Hay que atribuírselo.
- La desigualdad (B4) de esa prueba, por integración contra `∇^⊥ζ`, es el argumento del Teorema A sin peso y sin el término `sen δ`.
- El apéndice A define distancias entre singularidades a partir de seminormas generales equivalentes a la de W^{1,1}. Eso incluye pesos acotados entre constantes positivas, no el peso `ρ|m|`, que se anula en los ceros. Prueba una desigualdad y deja la otra como problema abierto 8.
- No aparece ninguna cota de Lipschitz prescrita, ningún coste `1−cos` ni velocidad alguna. Las funciones Lipschitz que construye tienen constante sin controlar.

Con esto, lo que queda como propio del Teorema B es el conjunto bueno `S_K`, la extensión con constante exactamente K y el cálculo de la pérdida en el tubo.


El enlace de la propuesta (`perso.uclouvain.be/augusto.ponce/07.pdf`) corta la conexión. Por autores y tema parece el mismo artículo, pero no se ha podido comprobar.

**Canevari, Majumdar, Stroffolini y Wang ([2208.01586](https://arxiv.org/abs/2208.01586)); Canevari, Dipasquale y Stroffolini ([2603.01985](https://arxiv.org/abs/2603.01985)).** Paredes entre defectos no orientables a lo largo de una conexión mínima, y cota inferior óptima para la longitud de salto de un levantamiento, relativa al dominio. Es lo más próximo en estructura. Diferencias: energía de Ginzburg–Landau o longitud euclídea, defectos sin signo, sin cota dura de gradiente y sin peso `ρ|m|`.

**Goldman, Merlet y Millot ([1711.08668](https://arxiv.org/abs/1711.08668)); Badal y colaboradores ([1612.03128](https://arxiv.org/abs/1612.03128)).** Vórtices fraccionarios unidos por discontinuidades, con convergencia gamma. En el primero el límite es de tipo Steiner. Aquí el coste es lineal en la multiplicidad, así que no hay Steiner.

**Bellettini, Marziani y Scala ([2505.08731](https://arxiv.org/abs/2505.08731), [2601.20612](https://arxiv.org/abs/2601.20612)).** Levantamientos que minimizan el salto y límites de tipo Ambrosio–Tortorelli para mapas al círculo. Crecimiento lineal y cuadrático, no restricción dura. Una búsqueda de «Lipschitz» en 2601.20612 solo devuelve regularidad del dominio y funciones auxiliares.

**Lo que no se ha encontrado:** el funcional `∫ρ|m|(1−cos(u−arg m))` con `|∇u| ≤ K` y `K → ∞`, ni la cota a K finito.

## Precedentes de representación y topología

**Xiang y Li ([2006.06234](https://arxiv.org/abs/2006.06234)).** Cotas del error **máximo** que toda función continua debe cometer. No cuantifican el error integrado ni dependen de la pendiente.

**Dym, Lawrence y Siegel ([2402.16077](https://arxiv.org/abs/2402.16077)).** Imposibilidad de canonicalización continua y alternativa con marcos ponderados. Sugiere un rival legítimo: mezclar políticas. Aquí no ayuda, porque una mezcla de políticas admisibles nunca mejora a la mejor de ellas.

**Pavešić ([1809.09021](https://arxiv.org/abs/1809.09021)).** Complejidad como número mínimo de secciones parciales continuas. Mide cuántas ramas hacen falta, no el coste de usar una sola.

**Zou y colaboradores ([2403.12847](https://arxiv.org/abs/2403.12847)); Esmaeili y colaboradores ([2312.07529](https://arxiv.org/abs/2312.07529)).** Obstrucción topológica en aprendizaje por refuerzo seguro y en codificadores. Resultados cualitativos. El primero propone políticas multivaluadas, lo que refuerza la crítica al contrato sin memoria.

## Precedentes de cálculo

**Herszterg, Poggi y Vidal ([1812.08277](https://arxiv.org/abs/1812.08277)).** Cortes entre residuos ±1 como bosque equilibrado, NP-difícil. Señalan que Buckland y colaboradores (1995) usaron emparejamiento de coste mínimo y Chen y Zebker flujo en redes. El transporte de la sección 4 es, como algoritmo, el de Buckland con un peso particular.

**Ishikawa; Pock, Cremers, Bischof y Chambolle (2010).** Los problemas variacionales con incógnita **escalar** y término convexo en el gradiente admiten solución global por elevación o corte mínimo. *Conocimiento general; solo se ha visto el resumen de búsqueda.* Al levantar la política a una fase real, el problema de la sección 1 cae en esta clase.

## Qué hacer antes de enviar

1. Revisar citas posteriores de Brezis, Mironescu y Ponce que contengan aproximación Lipschitz cuantitativa. Sus dos textos ya están revisados y no la contienen.
2. Lectura de la prueba del Teorema B por un especialista: comunicada como hecha el 23 de diciembre de 2026. Conviene archivar el informe.
3. Presentar `α_K` como instancia de BQO en un espacio de políticas.
