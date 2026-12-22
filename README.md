# Propagación de información y estrategias de contención en redes sociales

Práctica de AED1 (Tema 4: Grafos). El programa en C++ carga una red social no dirigida desde un fichero de aristas (`data/facebook_combined.txt`), ejecuta algoritmos de recorrido y conectividad sobre ella y exporta los resultados a CSV para poder compararlos y visualizarlos en un panel web local.

## Estructura del proyecto

- `src/main.cpp`: punto de entrada, lectura de argumentos y ejecución general.
- `src/grafo.h` / `src/grafo.cpp`: representación del grafo mediante lista de adyacencia, limpieza de bucles/duplicados y mapeo de IDs.
- `src/algoritmos.h` / `src/algoritmos.cpp`: implementación de BPA (BFS), BPP (DFS) iterativa, detección de ciclos y puntos de articulación (Tarjan).
- `src/experimentos.h` / `src/experimentos.cpp`: simulación de cortafuegos (aleatorio, hubs, Tarjan y Tarjan dinámico), guerra de información (`r=1` vs `r=2`), barrido de presupuesto `k` y exportación a CSV.
- `scripts/comparar_resultados.py`: imprime por consola un resumen en tablas a partir de los CSV.
- `scripts/generar_web.py`: genera `results/index.html` (panel interactivo offline con gráficas y vista 3D en WebGL).
- `data/facebook_combined.txt`: grafo de entrada.
- `results/`: carpeta donde se guardan los CSV y el HTML generados.

## Requisitos

- `g++` con soporte para C++17
- `make`
- `python3` (opcional: `networkx` para usar Louvain en la detección de comunidades del panel web; si no está instalado usa un método propio sin dependencias externas)
- Navegador moderno con soporte para WebGL (para visualizar el laboratorio 3D)

## Cómo compilar y ejecutar

Con el `Makefile`:

```bash
# Compilar y ejecutar toda la batería (simulación + resumen + web)
make todo

# Pasos por separado
make            # compila el ejecutable ./simulador
make run        # ejecuta la simulación y guarda los CSV en results/
make comparar   # muestra el resumen por terminal
make web        # genera results/index.html

# Limpiar compilado y resultados generados
make clean
```

También se puede ejecutar pasando el dataset y el ID del paciente cero por parámetro:

```bash
./simulador data/facebook_combined.txt 77
```

## Salida generada

En la carpeta `results/` se crean:

- `metricas.csv`: datos generales del grafo, componentes conexas por estrategia (incluyendo `componentes_dinamico`) y tiempos de ejecución en microsegundos.
- `propagacion.csv`: alcance acumulado en cada paso de BPA para cada estrategia.
- `guerra_info.csv`: evolución paso a paso de la competencia entre desinformación y desmentido (`r=1` y `r=2`).
- `barrido_k.csv`: comparativa de Hubs y Aleatorio variando el número de escudos `k` frente a Tarjan.
- `nodos_bfs.csv`: distancias y roles de cada nodo del grafo.
- `usuarios_clave.csv`: impacto individual (islas y nodos aislados) al bloquear solo cada nodo de Tarjan o Hub.
- `index.html`: anexo web interactivo (se abre directamente en el navegador).
