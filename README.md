# BO_VORTEX

Diseño bayesiano de experimentos para políticas de orientación Lipschitz cuando el óptimo de cada posición tiene defectos topológicos. Prototipo de investigación, sin validación en equipos físicos.

## Documentos, en orden de lectura

1. [Dictamen de originalidad](docs/01_dictamen_originalidad.md)
2. [Pruebas y auditoría de fórmulas](docs/02_pruebas.md)
3. [Pilotos y resultados negativos](docs/03_piloto.md)
4. [Protocolo de confirmación](docs/04_protocolo_confirmacion.md), congelado antes de ejecutar las semillas nuevas
5. **[Manuscrito completo en PDF](paper/manuscrito.pdf)** ([fuente](paper/manuscrito.tex)) y [versión en inglés](paper/manuscript_en.pdf) ([fuente](paper/manuscript_en.tex)), solo con lo que sobrevive; [resumen de una página](docs/05_manuscrito.md)
6. [Análisis exploratorios E4](docs/06_exploratorio_e4.md), posteriores a la confirmación
7. [Segundo protocolo](docs/07_protocolo_optica.md), congelado antes de sus semillas
8. [Espejo deformable continuo, E5](docs/08_optica_e5.md): la aplicación más favorable y su resultado
9. [Tercer protocolo](docs/09_protocolo_superficie.md), congelado antes de sus semillas
10. [Decisión de la superficie con turbulencia, E6](docs/10_superficie_e6.md)
11. [Cuarto protocolo](docs/11_protocolo_ley.md), congelado antes de sus semillas
12. [Ley de pérdida en configuraciones nuevas, E7](docs/12_ley_e7.md)

## Instalar y probar

```bash
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -r requirements.lock
OMP_NUM_THREADS=1 .venv/bin/python -m pytest -q -n 4      # unos 20 s
```

## Reproducir

Desde `experiments/`, con `OMP_NUM_THREADS=1` y cuatro núcleos:

| Orden | Qué hace | Tiempo |
|---|---|---|
| `python teorema.py 8` | `K C_K → 2πT` y cotas a K finito | 15 s |
| `python e0.py` | Un defecto, signo binario, 720 configuraciones | 20 s |
| `python e1.py 1001 42 e1_confirmacion` | Varios defectos, fase conocida | 4 min |
| `python e2.py A 2001 32 e2a_confirmacion` | GP, un paso | 2 min |
| `python e2.py B 2001 64 e2b_confirmacion` | GP, cinco pasos, modelo mal especificado | 6 min |
| `python e3.py 3001 24 e3_confirmacion` | Primer armónico y controladores con memoria | 10 s |
| `python confirmacion.py` | Contrastes fijados en el protocolo | 5 s |
| `python e4.py R 5001 14` | Régimen según la incertidumbre de fase | 3 min |
| `python e4.py D 0 1` y `python e4.py S 4001 28` | Pares próximos; comparador de suavizado | 15 s |
| `python e4.py I 2001 32` | Entropía de los óptimos locales | 3 min |
| `python e4.py E 1001 42` | E1 con una referencia mejor | 8 min |
| `python e4_suavizado_justo.py` | Comparador de suavizado corregido | 10 s |
| `python e5.py O 5101 60 e5o_confirmacion` | Óptica, fase desconocida | 30 min |
| `python e5.py T 6101 42 e5t_confirmacion conf` | Una lectura, fase a 10° | 2 min |
| `python e5.py C 7101 140 e5c_confirmacion conf` | Óptica calibrada con deriva | 20 min |
| `python e5.py D 81 24 e5d_despliegue` | Cómo decidir la superficie | 20 s |
| `python confirmacion_optica.py` | Contrastes del segundo protocolo | 5 s |
| `python e6.py 9101 60 e6_confirmacion` | Turbulencia, decisión de la superficie | 3 min |
| `python e6.py 9201 24 e6_sens_Dr0_12 512 4.8 6,3 12` | Sensibilidad a D/r0 | 40 s |
| `python e6.py 9301 12 e6_sens_malla1024 1024 4.8 12,6` | Sensibilidad a la malla | 1 min |
| `python confirmacion_superficie.py` | Contrastes del tercer protocolo | 5 s |
| `python e7.py 9501 40 e7_confirmacion 5,10,16 0.4,0.8 4,8 ancho` | Ley de pérdida, configuraciones nuevas | 3 min |
| `python ajuste_ley.py` y `python confirmacion_ley.py` | Ajuste exploratorio y contrastes del cuarto protocolo | 10 s |
| `python rival_recuento.py` | Comprobación posterior: recuento con exponentes libres | 5 s |
| `python verifica_manuscrito.py manuscrito.tex manuscript_en.tex` | Recalcula las cifras de los manuscritos | 20 s |
| `python figuras.py` | Figuras del manuscrito | 5 s |
| `latexmk -pdf manuscrito.tex manuscript_en.tex`, desde `paper/` | Manuscrito (necesita TeX Live con español) | 10 s |

Cada JSON de `results/` guarda configuración, semilla base, commit, versiones y tiempos.

## Módulos de `src/bovortex`

| Módulo | Contenido |
|---|---|
| `analytic` | Cotas cerradas de las secciones 2 y 3 |
| `ramp_quadrature` | Integración directa, independiente de las cotas |
| `fields` | Campos con defectos y amplitudes aleatorias |
| `lattice` | Retícula P1 que cubre el disco |
| `charges` | Ceros y grados |
| `transport` | Distancias con peso, emparejamiento, pesos `ρ\|m\|` y `w_K` |
| `policy` | Corte mínimo global, cortes con McShane y refinado P1 |
| `posterior` | Mezcla finita y GP vectorial |
| `acquisition` | KG puntual, KG con biblioteca de políticas y proxy de transporte |
| `turbulence` | Pantallas de Kolmogorov y propagación por espectro angular |
| `reconstruct` | LSPV, cortes por flujo, ajuste al espejo y ascenso |
| `evaluation` | Evaluador polar propio, ajeno al solver |
