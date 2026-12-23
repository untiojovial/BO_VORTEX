# BO_VORTEX

Diseño bayesiano de experimentos para políticas de orientación Lipschitz cuando el óptimo de cada posición tiene defectos topológicos. Prototipo de investigación, sin validación en equipos físicos.

## Documentos, en orden de lectura

1. [Dictamen de originalidad](docs/01_dictamen_originalidad.md)
2. [Pruebas y auditoría de fórmulas](docs/02_pruebas.md)
3. [Pilotos y resultados negativos](docs/03_piloto.md)
4. [Protocolo de confirmación](docs/04_protocolo_confirmacion.md), congelado antes de ejecutar las semillas nuevas
5. [Manuscrito breve](docs/05_manuscrito.md), solo con lo que sobrevive
6. [Análisis exploratorios E4](docs/06_exploratorio_e4.md), posteriores a la confirmación
7. [Segundo protocolo](docs/07_protocolo_optica.md), congelado antes de sus semillas
8. [Espejo deformable continuo, E5](docs/08_optica_e5.md): la aplicación más favorable y su resultado

## Instalar y probar

```bash
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -r requirements.lock
OMP_NUM_THREADS=1 .venv/bin/python -m pytest -q -n 4      # unos 10 s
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
| `evaluation` | Evaluador polar propio, ajeno al solver |
