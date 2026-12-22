# Protocolo de confirmación

Congelado en el commit que introduce este archivo, antes de ejecutar ninguna semilla de confirmación.
Los pilotos usaron las semillas base 11 (E1), 21 (E2) y 31 (E3). La confirmación usa 1001, 2001 y 3001.

## Unidades y tamaños

La unidad es la familia de campos (E1, E2) o el campo (E3). Todos los métodos ven la misma familia, el mismo menú, el mismo posterior y el mismo solver terminal.

| Experimento | n | Origen del tamaño |
|---|---|---|
| E1, un paso, fase conocida | 42 | 36 dan potencia 0,9 para H2; se redondea a múltiplo de 7 configuraciones de carga |
| E2-A, un paso, GP | 32 | 18 bastan para estimar H3 con margen 0,02 |
| E2-B, cinco pasos, tres escenarios | 64 | 48 en el escenario más exigente con señal en el piloto |
| E3, controladores / armónico | 24 / 96 | efecto muy grande en el piloto |

## Hipótesis primarias

Intervalos bootstrap por familias (10 000 réplicas) al 98,75 %, que es Bonferroni para cuatro contrastes.
«Riesgo» es `E P(F) − E V_K(m')`. La diferencia relativa es la media de las diferencias pareadas entre el riesgo medio de la biblioteca.

- **H1. El transporte sustituye al optimizador acoplado (E1).** El riesgo relativo de `transporte_K` frente a `kg_biblioteca` queda por debajo de +2 %. Se confirma si el extremo superior es < 0,02.
- **H2. Tener en cuenta la política mejora a informarse sobre el campo (E1).** Riesgo de `info_campo` mayor que el de `kg_biblioteca`. Se confirma si el extremo inferior es > 0.
- **H3. En un GP genérico el término topológico importa poco (E2-A).** El KG puntual captura al menos el 95 % del mejor valor de un paso. Se confirma si el extremo inferior de la fracción media es > 0,95. Es una hipótesis contraria al interés del artículo.
- **H4. Ventaja secuencial (E2-B).** Valor desplegado de `kg_biblioteca` menos el de `kg_puntual`, promediado por semilla sobre los tres escenarios, mayor que 0. Se confirma si el extremo inferior es > 0.

## Reglas de decisión fijadas de antemano

- **Ventaja de cálculo.** Se afirma solo si `transporte_K` tarda menos que `kg_biblioteca` en la mediana de E1 **y** de E2-A. En el piloto de E1 no ocurre.
- **Afirmación aplicada (E3).** Se retira si la mediana de R² del primer armónico en ángulos reservados es < 0,9 en cualquiera de las tres suavidades.
- **Contrato sin memoria (E3).** Si el controlador con memoria reduce la pérdida relativa a menos de la mitad, el artículo debe decir en el resumen que el coste es una propiedad de las políticas sin memoria.

## Medidas secundarias

Fracción del valor alcanzable, `max_varianza`, `transporte_limite`, aleatoria, resultados por escenario, segundos por decisión, hueco entre la mejor política y `2πT_{w_K}`. Se informan sin contraste.

## Limitaciones conocidas antes de ejecutar

- La referencia de E1 y E2-A es una biblioteca grande en otra malla, no un óptimo certificado. El hueco frente a la cota inferior se informa.
- `kg_biblioteca` y la referencia comparten arquitectura, lo que puede favorecer a la biblioteca. Por eso H1 mide no inferioridad y no superioridad del transporte.
- En E2-B el oráculo optimiza el primer armónico; con segundo armónico es el mejor competidor disponible, no una cota.
- Los pilotos ya sugerían H1, H2 y H3.
- No se implementan la adquisición sobre óptimos locales de tipo entropía en E2 (en E1 es idénticamente nula y equivale a la aleatoria) ni el comparador de suavizado posterior.
