# Tendencias locales de restauración con Kaiju y MAGs

[English methods and input dictionary](README.md) · [Cuantificación de MAGs](../../../upstream/mag_quantification/README_ES.md)

Esta sección reproduce las dos tablas y las cuatro figuras del informe 34 a partir de las matrices cuantificadas. La numeración de tablas y figuras corresponde al informe local. El análisis se ejecuta por separado del flujo en R, de Kraken y de la comparación Kaiju–KO.

## Cómo ejecutar el análisis

Ejecuta estos comandos con Bash y Python 3.12 desde la raíz del repositorio. La hora se obtiene de la base de zonas horarias del sistema o del paquete tzdata de Python. Del paquete de datos de cada análisis solo necesitas la carpeta `inputs/`. Las matrices y los metadatos se distribuyen por separado. Si tienes los dos ZIP originales, extráelos bajo `data/` conservando sus directorios.

```bash
seccion=workflow/03_taxonomic_structure/31_34_local_gradients
python3.12 -m venv local_runs/venv_gradientes
source local_runs/venv_gradientes/bin/activate
python -m pip install -r "$seccion/requirements.txt"
python "$seccion/test_gradients.py" -v

mags=data/31_MAGs_por_sitio_y_profundidad/inputs
kaiju=data/32_Kaiju_local_reproducible/inputs
python "$seccion/run_all.py" --mags "$mags" --kaiju "$kaiju" --check-inputs
python "$seccion/run_all.py" --mags "$mags" --kaiju "$kaiju"
```

Las siete pruebas con datos simulados se pueden ejecutar sin las matrices del estudio. El primer comando de `run_all.py` comprueba las huellas SHA-256 de los [ocho archivos tabulares](inputs.json) y de [los metadatos vigentes](../../../config/canonical_metadata.json). El segundo ejecuta el análisis. Los dos directorios deben contener el mismo archivo `metadata_restauracion_manglares.csv`. También puedes indicar la misma carpeta en ambas opciones si ya reuniste los nueve archivos. La ejecución usa las comprobaciones de Python y debe realizarse sin `-O`.

La carpeta predeterminada es `local_runs/34_local_gradients_YYYYMMDD_HHMMSS/`. El sello temporal usa la hora de Ciudad de México. Con `--out` puedes indicar otra ruta nueva. El programa conserva las ejecuciones anteriores y escribe `run_summary.json` al finalizar las cuatro etapas. Cada una deja su propia carpeta y registro. Los resultados incluyen información por muestra y deben permanecer fuera de Git.

## Diseño e interpretación

Analizamos 51 metagenomas de 17 perfiles en Carmen, Cozumel y Tuxpan. Cada perfil aporta muestras de 5, 20 y 40 cm. Cada combinación de sitio y profundidad tiene su propia comparación. El perfil es la unidad de réplica. Solo Intermedio en Carmen y Cozumel tiene dos perfiles por sitio. El diseño transversal permite comparar condiciones observadas.

| Etapa | Pregunta y productos |
| --- | --- |
| [31](31_local_MAG_trends.py) | ¿Qué MAGs cambian a lo largo del gradiente local? Usa lecturas individuales de 1,540 genomas. Conserva la fracción cubierta y examina la sensibilidad a la cobertura y al alineamiento. |
| [32](32_local_Kaiju_trends.py) | ¿Qué asignaciones a especie cambian? Usa pares de lecturas de 22,220 taxids bacterianos y arqueanos, incluidos los nombres provisionales. Examina seis variantes de transformación o filtrado. |
| [33](33_evaluate_gradient.py) | ¿Cuánto cambia el resultado al incluir Conservado como quinto grupo o cambiar de escala? Cruza ambos factores, recalcula distancias y comprueba por separado los dos perfiles intermedios cuando existen. |
| [34](34_integrate.py) | Comprueba que ambas matrices comparen las mismas muestras y referencias. Genera las dos tablas, los 36 ejemplos ilustrados, los diagnósticos y las figuras en PNG a 600 ppp y PDF vectorial. |

El análisis del informe usa `reference_four_groups`. Compara **Degradado → Temprano → Intermedio → Avanzado**. El perfil conservado de la misma localidad y profundidad proporciona la referencia. La distancia de Aitchison mide la semejanza de la comunidad completa. Para cada taxid o MAG se usa el log₂ del cociente entre su proporción corregida y la del Conservado local. Una pseudocuenta de uno se suma a cada conteo antes de calcular las proporciones. El valor cero del cociente logarítmico indica igualdad con la referencia.

La alternativa `five_groups` incluye Conservado como quinto grupo y usa CLR. Conviene comparar el sentido de los cambios dentro de cada catálogo. Los dos catálogos difieren en dimensión y en unidad de conteo.

La prueba bilateral exacta de Jonckheere–Terpstra enumera las asignaciones posibles de estadios dentro de cada sitio y profundidad. El ajuste de Benjamini–Hochberg incluye todos los taxids o MAGs de cada comparación local. Las nueve pruebas comunitarias se ajustan por separado en cada matriz. El valor q de la tabla 1 corresponde al orden de los cuatro estadios. La tabla 2 cuenta combinaciones de unidad, sitio y profundidad.

Para ilustrar una tendencia se requieren medias sin inversiones, extremos distintos y una proporción media de al menos 0.01 % en dos o más estadios. El filtro se aplica después de las pruebas. Se priorizan los casos con respaldo en la referencia, estabilidad y concordancia entre perfiles. Cien pares asignados por Kaiju y 50 % del genoma cubierto en MAGs son criterios de respaldo diferentes. La [guía técnica](README.md#tests-and-selection) detalla el orden de selección y los análisis de sensibilidad.

Los ejemplos son exploratorios. El análisis evalúa tendencias ordinales y no calcula IndVal. Un aumento o una disminución de abundancia relativa puede acercarse al Conservado, alejarse o cruzar su valor. Un único perfil conservado por sitio impide estimar la variabilidad natural de la referencia.

## Dónde consultar los resultados

- Las carpetas 31 y 32 incluyen observaciones, medias, pruebas, sensibilidades y clasificaciones locales completas. Cada archivo `validation.json` resume las comprobaciones numéricas.
- La carpeta 33 contiene la comparación de escalas y estadios, la sensibilidad de las distancias y el ejemplo de *Bauldia litoralis*.
- La carpeta 34 contiene `table_1.csv`, `table_2.csv`, `selected_examples.csv` y `diagnostics.csv`. La figura 1 presenta las distancias comunitarias. Las figuras 2, 3 y 4 corresponden a Carmen, Cozumel y Tuxpan.
