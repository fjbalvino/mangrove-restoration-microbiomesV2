# Restauración de manglares · V2

**Locality and depth shape a shared microbial functional repertoire across mangrove restoration stages**

V2 es el repositorio definitivo del manuscrito integrado. El [mapa de figuras y tablas](docs/MANUSCRIPT_WORKFLOW.md) distingue la versión actual de cinco figuras y los análisis de la versión previa.

Para generar las Figuras 1–5 y S11–S12 en R con ggplot2, [ejecuta el paso 41](workflow/08_figures_tables/41_ggplot/README.md) al terminar los análisis numéricos. Las visualizaciones anteriores se conservan como versiones intermedias.

1. La Figura 1 usa el [análisis ambiental 22](workflow/01_environment_indices/22_ENVIRONMENT_PCA.md) y la [visualización 23](workflow/01_environment_indices/23_MANUSCRIPT_ENVIRONMENT.md).
2. La Figura 2 usa [Kaiju y KO en el análisis 26](workflow/03_taxonomic_structure/26_taxonomy_function/README.md). La clasificación por especie y el reclutamiento de lecturas a MAGs tienen denominadores distintos.
3. Los paneles intermedios de la Figura 3, la Figura 4, S6, S9 y S10 y las Tablas S3 y S6 usan los análisis 35–40. Define INPUTS como la carpeta con los paquetes privados 35, 37 y 38 y OUTPUT como una ruta de salida nueva. Usa Python 3.12, la base de zonas horarias del sistema y Lato.

```bash
python -m pip install -r workflow/05_functional_reference/39_40_shared_repertoire/requirements.txt
python run_integrated.py --inputs "$INPUTS" --out "$OUTPUT"
```

Consulta las [instrucciones de 35–38](workflow/05_functional_reference/35_38_local_synthesis/README_ES.md) y el [cálculo del núcleo y los contrastes de 39–40](workflow/05_functional_reference/39_40_shared_repertoire/README.md). Las matrices y los resultados individuales se distribuyen fuera de Git. El flujo de R se conserva para los análisis que siguen vigentes y para reproducir la versión histórica. Su numeración de figuras es la anterior.

## Integración ecológica final

Para evaluar cuánto aporta el núcleo a las diferencias entre localidades, [ejecuta 40A.2](workflow/05_functional_reference/40A2_core/README.md) con el Suplemento de datos 1 y las dos matrices RPK.

Una vez preparado el Suplemento de datos 1, [ejecuta 40B](workflow/05_functional_reference/40B_ecological_integration/README.md) para producir la versión intermedia de la Figura 3 de seis paneles y el Suplemento de datos 2. Usa las tres matrices verificadas y una carpeta de salida nueva.

Después de 40A.2 y 40B, [ejecuta 40B.2](workflow/05_functional_reference/40B2_local/README.md) para comparar las funciones de cada localidad por profundidad y estadio.

Ejecuta [40D.2](workflow/05_functional_reference/40D2_reference/README.md) para comparar los cuatro estadios y [40E](workflow/05_functional_reference/40E_synthesis/README.md) para generar la Figura 5 y el Suplemento de datos 3.

## Versión histórica de cinco figuras

La V2 conserva la organización `workflow/00`–`10` del repositorio original. Cada carpeta explica sus insumos, análisis y salidas; la correspondencia con el manuscrito está en [MANUSCRIPT_WORKFLOW.md](docs/MANUSCRIPT_WORKFLOW.md).

## Ejecución de la versión 0.5.0

1. Instala las dependencias siguiendo [environment/README.md](environment/README.md).
2. Descarga la [carpeta `data`](https://drive.google.com/drive/folders/1QZ5NGPbfG17Sf6_VOWfRJA8NK82mHVjz) completa y colócala dentro del repositorio. Debe existir `data/inputs.json`.
3. Ejecuta desde la raíz del repositorio:

```bash
Rscript run_analysis.R --inputs data/inputs.json --out local_runs/00_manuscript --workers 2
```

La carpeta ya incluye el mapa y las fotografías para las figuras S1–S5. Sus rutas están configuradas; no es necesario unir archivos ni añadir opciones al comando.

Se calculan los índices ambientales, HI y MHI; se preparan matrices funcionales y génicas; se ajustan los modelos; y se generan cinco figuras principales, tres figuras suplementarias analíticas y 28 secciones numéricas de las tablas 1 y S1–S10. Otras cinco figuras suplementarias se componen con el mapa y las fotografías originales de campo. Las imágenes quedan en `local_runs/00_manuscript/figures/`, las tablas en `tables/` y los registros en `logs/`.

## Ejecución por secciones

| Carpeta | Trabajo |
| --- | --- |
| `00_preflight` | Identidad de las 51 muestras y 17 perfiles completos |
| `01_environment_indices` | Ambiente, índices y modelos de mediciones de campo |
| `02_metagenomics` | Preparación de matrices KO/PFAM y selección génica desde conteos completos |
| `03_taxonomic_structure` | Diversidad y composición; comparaciones conjuntas con funciones |
| `04_taxonomic_change_points` | TITAN2 global y por profundidad, opcional |
| `05_functional_reference` | Composición funcional, repertorio conservado y proximidad a referencias |
| `06_gene_associations` | Modelos de asociación de genes con gradientes ambientales |
| `07_networks` | Redes retiradas del manuscrito actual |
| `08_figures_tables` | Figuras y tablas calculadas desde las salidas numéricas |
| `09_environment_enrichment` | Enriquecimientos KO/PFAM y módulos |
| `10_functional_cycles` | Carbono, nitrógeno, azufre, fósforo y metano/C1 |

El orden automático es `00,01,02,03,05,06,09,10,08`. Para avanzar por bloques:

```bash
Rscript run_analysis.R --inputs data/inputs.json --out local_runs/00_manuscript --sections 00,01
Rscript run_analysis.R --inputs data/inputs.json --out local_runs/00_manuscript --sections 02,03,05 --resume
Rscript run_analysis.R --inputs data/inputs.json --out local_runs/00_manuscript --sections 06,09,10,08 --resume
```

`--resume` omite secciones terminadas. No recupera un ajuste interrumpido a mitad del cálculo; conserva su registro y usa una carpeta nueva para repetirlo. Si cambias datos o parámetros, inicia una carpeta de resultados nueva. Sin `--out`, se crea una carpeta con fecha y hora.

Para volver a dibujar una figura ya calculada:

```bash
Rscript workflow/08_figures_tables/render_figures.R --run local_runs/00_manuscript --figures Figure_3_environmental_functions
```

## Gradientes locales con Kaiju y MAGs

Los [análisis 31–34](workflow/03_taxonomic_structure/31_34_local_gradients/README_ES.md) comparan cuatro estadios por sitio y profundidad con su referencia local conservada. El flujo independiente de Python comprueba los insumos y reproduce las pruebas de tendencia, los análisis de sensibilidad, las dos tablas y las cuatro figuras del informe local. La guía especifica los archivos externos y los comandos de ejecución.

## Semejanza con los sedimentos conservados de cada localidad

Los [análisis 35–38](workflow/05_functional_reference/35_38_local_synthesis/README_ES.md) integran especies de Kaiju, MAGs, química del sedimento, composición de KO y Pfam y conjuntos de marcadores funcionales. Este módulo de Python genera los insumos de la Figura 4 del manuscrito integrado e incluye un comando independiente para las figuras S9 y S10. El [mapa de figuras](docs/MANUSCRIPT_WORKFLOW.md#local-reference-synthesis) identifica las tablas que alimentan cada panel. El módulo usa matrices cuantificadas y se ejecuta por separado del flujo de R.

## Cuantificación de abundancias de MAGs

La nueva [sección de cuantificación de MAGs](upstream/mag_quantification/README_ES.md) documenta el procesamiento de las 51 muestras contra un catálogo común de 1,540 representantes de Bacteria y Archaea. Incluye el código Python ejecutado, los parámetros de minimap2 y CoverM, las definiciones de abundancia y cobertura, la agregación taxonómica y la auditoría independiente de las matrices.

Este procesamiento previo se ejecuta por separado de `run_analysis.R`; no sustituye los insumos taxonómicos del manuscrito ni la calibración de HI. La sección distingue los archivos necesarios para repetir el mapeo de los necesarios para revisar las matrices sin volver a alinear las lecturas.

## Alcance de los insumos

Los datos se distribuyen en la [carpeta del proyecto](https://drive.google.com/drive/folders/1QZ5NGPbfG17Sf6_VOWfRJA8NK82mHVjz); todavía no tienen un DOI de depósito público. El paquete contiene las matrices y los conteos cuantificados, los datos ambientales, las anotaciones y la calibración de índices. No necesita tablas de modelos previos, textos del manuscrito ni resultados numéricos transcritos.

El punto de partida son matrices y conteos, no FASTQ. La agregación previa de unidades nucleotídicas a KO/PFAM y el mapeo quedan fuera de esta ejecución. HI conserva su matriz taxonómica de calibración y se vuelve a calcular desde ella. Estos límites están detallados en [el diccionario de datos](docs/DATA_DICTIONARY.md).

Los archivos grandes de entrada se distribuyen por separado; las figuras, tablas y modelos generados no se incluyen en el control de versiones.

Para volver a componer únicamente el mapa y las fotografías (Figuras S1–S5):

```bash
Rscript workflow/08_figures_tables/render_field_context.R --input data/field_context --out local_runs/00_manuscript/figures
```

