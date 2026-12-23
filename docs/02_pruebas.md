# Pruebas y auditoría de fórmulas

Estado de cada afirmación: **P** probada aquí, **V** verificada numéricamente, **X** corregida o descartada.
Las pruebas las ha escrito el mismo agente que implementó el código. El 23 de diciembre de 2026 se comunicó que la lectura humana externa ya está hecha. El informe no está en el repositorio, así que aquí no se recoge ni su autoría ni sus observaciones.

## 1. Auditoría de las secciones 1–3 y 5

| Afirmación de la propuesta | Resultado | Comprobación |
|---|---|---|
| Descomposición del riesgo, `E P(F) − P(m) + C_K(m)` | P | Linealidad de la recompensa en F |
| `P(m_t) = 2/3` y KG puntual nulo en el disco | P, V | Simetría x→−x; en E1 el KG puntual calculado queda por debajo de 10⁻⁸ |
| `C_K(m_0) ≥ B_K` y forma cerrada | P, V | Integral a 40 dígitos, `tests/test_phase0.py` |
| `u_+` es K-Lipschitz, continua, igual a `Ky` cerca de 0 | P, V | 4·10⁵ pares aleatorios por K |
| Cotas `U`, `W`, `A_K` | P, V | 36 combinaciones de (K,b,η): la rampa integrada nunca las supera |
| Testigo (p, B_K, U, W, A_K, 96,95 %, 95,168 %, 78,94 %) | V | Todos los dígitos publicados coinciden |
| La consulta polar domina a las demás (Blackwell) | P | El coeficiente del signo es `η|z||tanh(bx)|·|cos| ≤ η tanh b` |
| Exceso entre `2p_n[C(0)−C(1)]` y `2ηp_nC(1)/(1−η)` | P, V | 720 casos de E0 (n = 1, 2, 4, 9); ninguna violación |
| α_K ≥ 0 | P | `V_K` es supremo de funcionales lineales y la media es martingala |
| Conjetura `K C_K → 2πT` | **P** (sección 3), V | 32 campos y K hasta 64 |
| Desigualdad `2πT ≤ KR + √(2IR)` | P, pero **superada** | La sección 2 da una cota sin término de error |
| «El objetivo trigonométrico es no convexo», usar multiarranque | X | Cierto, pero el problema discreto se resuelve **globalmente** por corte mínimo (sección 4) |
| Fantasías con Gauss–Hermite por componente | X | Rompe la martingala si σ es pequeño; se usa trapecio en y (sección 5) |

Ninguna fórmula de la propuesta ha resultado falsa.

## 2. Cota inferior exacta para todo K

**Hipótesis.** `D` disco (o convexo acotado), `ρ` continua y positiva en `D̄`, `m ∈ C¹(D̄;ℂ)` sin ceros en el borde y con un número finito de ceros simples `z_i` de grado `q_i = ±1`. Se escribe `∇θ = Im(m̄∇m)/|m|²`, definido fuera de los ceros, con `|∇θ| ≤ C/dist(·,{z_i})`.

Para un peso `w ≥ 0` continuo se define

`T_w(m) = sup{ Σ q_i φ(z_i) : φ Lipschitz, φ = 0 en ∂D, |∇φ| ≤ w c.t.p. }`.

**Teorema A.** Para todo `K > 0`,

`C_K(m) ≥ 2π T_{w_K}(m)`, con `w_K = ρ|m| / (K + |∇θ|)`.

*Prueba.* Sea `u` K-Lipschitz y `δ = u − θ` módulo 2π.

1. `S = sin δ = Im(e^{iu} m̄/|m|)` es una función global, acotada y localmente Lipschitz fuera de los ceros, con `∇S = cos δ (∇u − ∇θ)`. Por tanto `J = (1−cos δ)(∇u − ∇θ) = ∇(u − S) − ∇θ`, y `J ∈ L¹` porque `|∇θ| = O(1/r)`.
2. Sea `φ` admisible y `D_ε = D \ ∪B(z_i,ε)`. Como `∇^⊥φ` tiene divergencia nula y `φ = 0` en `∂D`, al integrar por partes solo quedan los círculos pequeños. En ellos `φ = φ(z_i) + O(ε)`, `u − S` es univaluada con gradiente `O(1/ε)` y `θ` acumula `2πq_i`. Al hacer `ε → 0`, `|∫ J·∇^⊥φ| = 2π|Σ q_i φ(z_i)|`.
3. `|J| ≤ (1−cos δ)(K + |∇θ|)` y `|∇φ| ≤ w_K`, luego `2πΣ q_iφ(z_i) ≤ ∫ (1−cos δ) ρ|m| = R(u)`. Se toma supremo en `φ` e ínfimo en `u`. ∎

**Relación con lo conocido.** El paso 1 escribe `J` como gradiente menos `∇θ`. El resto es la desigualdad fácil del Teorema 2 de Brezis, Mironescu y Ponce (2005), con peso. La primitiva `t − sen t` es el truco habitual de Modica y Mortola. Lo específico es absorber `|∇θ|` en el peso.

**Corolario 1.** Con `m = z`, `ρ = 1/π` se tiene `w_K = r²/(π(1+Kr))`. La función radial `φ(r) = ∫_r^1 w_K` da `2πT_{w_K} = B_K`. La cota de circunferencias de la sección 2.1 es un caso particular del Teorema A.

**Corolario 2.** `K C_K(m) ≥ 2πT_w(m) − O(1/K)`, con `w = ρ|m|`.
*Prueba.* `w − K w_K = w|∇θ|/(K+|∇θ|) ≤ G/K`, con `G = max ρ|∇m|`. La diferencia de coste a lo largo de un camino es a lo sumo `G·longitud/K`. Los caminos casi óptimos para `Kw_K` tienen longitud acotada uniformemente. Fuera de discos fijos alrededor de los ceros el peso está acotado inferiormente. En la corona `2^{-j-1} ≤ r ≤ 2^{-j}`, con `2^{-j} ≥ 1/K`, el peso es al menos `c2^{-j}`, y por optimalidad el coste dentro de la bola es a lo sumo `C4^{-j}`; la longitud es por tanto `O(2^{-j})`, que es sumable. En `r < 1/K` se sustituye el camino por cuerdas con coste `O(K^{-2})`. ∎

**Dualidad.** Sin peso, es el Teorema 3' del mismo artículo. `T_w` coincide con el coste mínimo de emparejar cargas opuestas o llevarlas al borde con distancia `d_w`. El dual del flujo es `max Σq_i a_i` con `|a_i − a_j| ≤ d_w(z_i,z_j)` y `|a_i| ≤ d_w(z_i,∂D)`. La matriz es totalmente unimodular, así que hay óptimo entero. Un potencial óptimo se extiende con `φ(x) = min{ min_i (a_i + d_w(x,z_i)), d_w(x,∂D) }`, que es 1-Lipschitz para `d_w`. Al revés, `|∇φ| ≤ w` implica `|φ(p)−φ(q)| ≤ d_w(p,q)` por regularización, porque `w` es continuo.

## 3. Cota superior. La conjetura es un teorema

**Teorema B.** Con las mismas hipótesis, `lim_{K→∞} K C_K(m) = 2π T_w(m)`, con `w = ρ|m|`.

Basta `C¹`; la propuesta pedía `C²` y `ρ ∈ C¹`. Falta la cota superior. La construcción evita el pegado de franjas que la propuesta señalaba como paso más vulnerable.

**Paso 1. Arcos.** Dado `η > 0` existen arcos `C²` disjuntos, encajados, que unen cada cero con otro de signo opuesto o con el borde (que cortan transversalmente), con coste total `≤ T_w + η`. Se parte de poligonales casi óptimas en posición general que evitan los demás ceros, orientadas de + a −. En cada cruce se hace la reconexión orientada, que sustituye el cruce por dos arcos sin cruce y cambia el coste tan poco como se quiera. Queda una 1-variedad orientada encajada con los mismos extremos. Se descartan los ciclos y los arcos de borde a borde, lo que no aumenta el coste. Se redondean las esquinas.

**Paso 2. Rama de la fase.** (Sin peso, este paso está en la prueba del Teorema 1' de Brezis, Mironescu y Ponce, [Complements](https://hal.science/hal-00747667), apéndice B.) Sea `Γ` la unión de arcos. Un lazo en `D\Γ` rodea a la vez los dos extremos de cada arco interior, con grado total 0, y no rodea ceros unidos al borde. La fase tiene una rama `θ` de clase `C¹` en `D\Γ`, con salto `±2π` en cada arco y oscilación finita `M`. Se extienden `m`, `ρ` y los arcos a un disco algo mayor para no tratar el borde aparte.

**Paso 3. Restricción a un conjunto bueno.** Fijar `ε ∈ (0,1)`, `h = (1+ε)π/K`, `r_K = K^{-2/3}` y

`S_K = { x : dist(x,Γ) ≥ h, dist(x,{z_i}) ≥ r_K }`.

*Afirmación:* para K grande, `θ` es K-Lipschitz en `S_K` para la distancia **euclídea**. Sean `x, y ∈ S_K`.

- Si `|x−y| ≥ M/K`, es trivial.
- Si `|x−y| < M/K`, el segmento está a distancia `≥ r_K/2` de los ceros y allí `|∇θ| ≤ CK^{2/3}`. Para K grande solo puede tocar un arco, que separa la bola en dos lados.
  - Mismo lado: el salto neto es 0 y `|θ(x)−θ(y)| ≤ CK^{2/3}|x−y| ≤ K|x−y|`.
  - Lados opuestos: el segmento corta a `Γ`, luego `|x−y| ≥ 2h = 2π(1+ε)/K`. Por otra parte `|θ(x)−θ(y)| ≤ 2π + O(K^{-1/3}) ≤ 2π(1+ε) ≤ K|x−y|`.

**Paso 4. Extensión.** McShane: `u(x) = min_{y∈S_K}(θ(y) + K|x−y|)` es K-Lipschitz en todo el disco e igual a `θ` en `S_K`. No hay que pegar rampas ni agujeros.

**Paso 5. Pérdida.** Fuera de los discos y del tubo la pérdida es 0. En los discos es `O(r_K³) = O(K^{-2})`. En el tubo, con `x = γ(s)+t n(s)`, los puntos `t = ±h` están en `S_K` y sus valores difieren en `2π + o(1)`. Con `e(t) = u − θ⁻(γ(s))`, la cota de Lipschitz desde ambos lados obliga a

`|e(t) − (π + Kt)| ≤ επ + o(1)` para `|t| ≤ h`.

La función interpoladora es casi lineal sin haberla impuesto. Así

`∫_{-h}^{h} (1−cos e) dt ≤ (1/K)[2π(1+ε) + 2π²ε(1+ε) + o(1)]`.

El jacobiano y la variación de `w` aportan `1 + O(h)`. Por tanto `limsup K C_K ≤ [2π(1+ε) + 2π²ε(1+ε)](T_w + η)`. Se hacen tender `ε, η → 0`. ∎

**Alcance.**

- Son límites de valores mínimos. No se afirma convergencia gamma.
- Para grado `|q_i| > 1` haría falta permitir varios arcos en un cero y `|∇θ| = O(1/r)`. No se ha escrito.
- En dominios con agujeros o no convexos el Teorema B no se aplica tal cual. En un anillo, un campo sin ceros con periodo no trivial tiene coste 0, porque la política puede dar la vuelta.
- Falta una velocidad para la cota superior.

**Comprobación numérica** (`experiments/teorema.py`, 8 campos con 1 a 5 ceros por cada K). Cocientes frente a `2πT_w`, mediana:

| K | cota inferior, Teorema A | mejor política admisible | hueco relativo, mediana (máx.) |
|---|---|---|---|
| 8 | 0,554 | 0,767 | 22,9 % (33,1 %) |
| 16 | 0,703 | 0,805 | 10,1 % (22,4 %) |
| 32 | 0,820 | 0,873 | 4,0 % (12,2 %) |
| 64 | 0,898 | 0,927 | 1,6 % (5,9 %) |

Consecuencia práctica: a K moderado `2πT_w/K` sobrestima el coste entre un 13 % y un 30 %. Conviene usar `2πT_{w_K}`. La cota inferior numérica hereda el error del grafo de distancias, de un 0,5 % por exceso; no es un certificado aritmético.

## 4. El problema de política se resuelve globalmente

En una retícula con valores `u_i` múltiplos de `Kh/p`, minimizar `Σc_i(u_i)` con `|u_i−u_j| ≤ K|x_i−x_j|` tiene interacciones convexas en `u_i−u_j`. La construcción de Ishikawa lo convierte en un corte mínimo exacto para costes `c_i` arbitrarios. La prueba `test_mincut_is_global_vs_linear_program` lo compara con la relajación lineal. Con *push-relabel* cuesta 0,3–1,7 s en los tamaños usados.

Este hecho debilita la tesis de que el optimizador acoplado sea caro.

## 5. Dos observaciones para la adquisición

**Biblioteca de políticas.** Para políticas admisibles `u_1,…,u_L` fijas, `max_l ∫ρRe(m e^{-iu_l})` es un máximo de funcionales lineales de la media y nunca supera a `V_K(m)`. El KG acoplado se reduce entonces al KG clásico de creencias correladas. El transporte sirve para generar las `u_l` y para acotar el error con el Teorema A.

**Cuadratura.** Con mezclas finitas, `Σ_s pr_s W_sj = w_j` debe cumplirse casi exactamente. Con el trapecio en `y` y paso `σ` el error es del orden de `2e^{-2π²}`. Con Gauss–Hermite de 3 nodos por componente el error en el término puntual fue de 0,013, mayor que la señal, e **invalidó el primer piloto de E1**. Conviene comprobar que el KG puntual es nulo con fase conocida antes de creer cualquier tabla.

## 6. Contraejemplos y límites

1. **Sin defectos también hay coste.** Si `sup|∇θ| > K`, puede ocurrir `C_K > 0` con `T = 0`. El proxy de transporte es ciego a ese término.
2. **Pares próximos.** Si dos cargas opuestas se acercan a distancia `d`, `T = O(d²)` y el proxy varía de forma continua, pero la aproximación asintótica exige `Kd ≫ 1`. Medido en E4: `2πT/K` dobla el coste si `Kd ≲ 2` y lo sobrestima un 20 % con `Kd ≈ 26`.
3. **Memoria.** Un controlador que recuerda la rama sigue `θ` a lo largo de cualquier trayectoria que evite los ceros. El coste topológico es una propiedad del contrato sin memoria, no de la tarea.
4. **El proxy no es una adquisición válida por sí solo.** `P − 2πT/K` no es convexa en `m`; puede dar valores negativos si cambia la fase.
