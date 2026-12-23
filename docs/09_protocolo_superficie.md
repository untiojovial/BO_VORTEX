# Tercer protocolo: decisión de la superficie con turbulencia (E6)

Fijado el 23 de diciembre de 2026 **antes** de ejecutar las semillas nuevas. Es una familia distinta de H1–H4 y H5–H8, que no se reabren.

## Pregunta

E5 mostró que en óptica casi todo se juega al decidir la superficie, no al elegir lecturas. Aquí se mide, con campo conocido o medido con ruido, cuánto aportan los cortes de transporte del Teorema A frente a los reconstructores con cortes de la óptica adaptativa.

**El algoritmo no es nuevo y no se presentará como tal.** El desenvolvimiento por flujo de coste mínimo es de Costantini (1998). Llevar los cortes por zonas oscuras es de Fried y Vaughn (1992). Lo que se contrasta es la predicción de los teoremas: qué peso usar y cuánto se pierde.

## Simulación

- Onda plana, turbulencia de Kolmogorov uniforme, 8 pantallas, D/r0 = 8, propagación por espectro angular. Malla de 512 puntos y 4,8 radios de lado.
- Rytov (varianza de log-amplitud en teoría débil) 0,3, 0,6 y 1,0.
- La cámara mide el campo complejo promediado por píxel, sin ruido o con SNR 4 por cuadratura. Es un sensor ideal de campo, no un Shack–Hartmann.
- Espejo continuo de influencias gaussianas, acoplamiento 0,15, paso de 4 píxeles: 0,90 y 0,45 r0.
- Rendimiento: `|∫F e^{-iu}|² / (∫|F|)²` sobre el campo fino verdadero. Un punto es 0,01.

**Error corregido antes de fijar esto.** El primer piloto (semilla 91, `e6_piloto_dominio_estrecho.json`) usaba un dominio de 2,4 radios. La intensidad media salía 1,09–1,14 en lugar de 1 y había el doble de vórtices con Rytov 0,3. Con 4,8 radios la intensidad es 1,00–1,04 y las cargas y `T` coinciden, dentro del error, con 7,2 radios y con una malla el doble de fina. El piloto válido es la semilla 96.

## Rivales

| Nombre | Qué hace |
|---|---|
| `mc`, `mc_ponderado` | mínimos cuadrados de las diferencias de fase |
| `lspv7` | mínimos cuadrados más valor principal del resto con 7 desplazamientos; elige el corte más corto ponderado por irradiancia |
| `lspv32_envolvente` | 32 desplazamientos y elección por el rendimiento medido en el espejo |
| `flujo_irradiancia`, `flujo_amplitud`, `flujo_K` | flujo de coste mínimo con peso `\|F\|²`, `\|F\|` y `\|F\|/(K+\|∇arg F\|)`, `K = 2π/paso` |
| `+ascenso` | 20 iteraciones de ascenso monótono del rendimiento medido |

El artículo de LSPV+7 (Steinbock, Hyde y Schmidt, 2014) **no se ha podido leer**; la implementación sigue su resumen y el de Venema y Schmidt (2008). Por eso el rival principal es la envolvente, que da al menos el rendimiento medido de cualquier regla que elija entre esos 32 desplazamientos.

## Hipótesis

Unidad: la semilla, promediando Rytov, paso y ruido. Bootstrap de 10 000 réplicas al 98,75 %, Bonferroni para cuatro. **n = 60**, semilla base 9101.

| | Contraste | Piloto | n para potencia 0,9 |
|---|---|---|---|
| **H9** | `flujo_K` − `lspv32_envolvente` > 0 | +3,09 | 2 |
| **H10** | con ascenso, partir de los cortes gana a partir de `mc_ponderado` | +0,94 | 3 |
| **H11** | `flujo_K` − `flujo_irradiancia` > 0 | +0,25 | 26 |
| **H12** | `1 − √rendimiento = a·T + b` con los coeficientes del piloto predice campos nuevos: R² > 0,8 en ambos pasos | 0,91 y 0,94 | — |

Coeficientes congelados para H12: `a, b` = 0,23272, 0,07093 (paso 0,90 r0) y 0,13459, 0,03435 (0,45 r0). `T` es el coste de corte con peso `|F|` en la cámara sin ruido, dividido por `∫|F|`. El Teorema B con `K = 2π/paso` predice pendiente igual al paso: 0,225 y 0,1125.

## Reglas de decisión

- H9 es relevante en la práctica si el extremo inferior es de al menos 1 punto.
- H11 es relevante si el extremo inferior es de al menos 0,5. Si el superior es menor que 0,5, se dirá que el peso de irradiancia ya usado basta.
- Si H10 falla, se dirá que un ascenso local vuelve innecesaria la topología.
- Se informará siempre por nivel de Rytov: en el piloto la ventaja con 0,3 es casi nula (+0,09).

## Secundarias, sin contraste

Resultados por Rytov, resto de pares y dos sensibilidades: malla de 1024 puntos (semilla 9301, n = 12) y D/r0 = 12 (semilla 9201, n = 24), ambas con Rytov 0,3 y 0,6. En la segunda la ley de H12 se aplica sin reajustar.

## Limitaciones conocidas

- Corrección estática de un solo fotograma, sin bucle cerrado, retardo ni saturación.
- El sensor mide el campo; un Shack–Hartmann no ve bien los vórtices.
- Los tiempos son de Python sin optimizar en una CPU compartida.
