# Cuantificación de abundancias de MAGs

[Código y ejecución](README.md) · [Métodos y definiciones completas](METHODS.md) · [Registro de la ejecución](provenance/05_run_manifest.json)

Esta sección documenta cómo se construyeron las matrices **MAG × muestra** y **taxón × muestra** para los 51 metagenomas del proyecto de restauración. Se cuantificaron los **1,540 representantes desreplicados del catálogo global_v2**, que incluyen **1,339 Bacteria y 201 Archaea**.

La sección incluye el código Python que se ejecutó en el servidor y el auditor posterior. Es un procesamiento previo independiente del flujo estadístico en R. No cambia los insumos taxonómicos del manuscrito ni recalcula HI. La cuantificación funcional KO/PFAM utiliza otra referencia y otra unidad de conteo, descritas en [QUANTIFICATION.md](../../docs/QUANTIFICATION.md).

## Procedimiento ejecutado

1. **Validar la cohorte y los archivos.** Se cotejaron los 51 identificadores con los metadatos canónicos, los FASTQ filtrados y sus reportes fastp. El total de entrada es `after_filtering.total_reads`: lecturas individuales de R1 + R2. Se verificaron tamaños, huellas de archivos y las primeras 100 parejas de encabezados. Esta última comprobación es de una porción inicial, no una auditoría completa de sincronización.
2. **Construir una referencia común.** Se concatenaron los FASTA de los 1,540 representantes y se asignaron identificadores únicos a sus contigs, conservando la correspondencia con los nombres originales. La referencia contiene 575,286 contigs y 4,412,130,051 bases. La tabla sin encabezado `genome_definition.tsv` relaciona cada contig con un único MAG.
3. **Crear un índice competitivo único.** Minimap2 2.17-r941 utilizó el preset `sr` y `-I 8G`; el log confirmó una sola parte del índice. Todas las muestras se alinearon contra el catálogo completo.
4. **Alinear y ordenar.** Se ejecutó `minimap2 -ax sr --secondary=no -t 16` con R1 y R2, seguido por `samtools sort -@ 4 -m 1G`. Los BAM conservaron las lecturas sin alineamiento. Se comprobó su integridad, orden, referencia y número de registros primarios con samtools 1.12, y se generó su índice.
5. **Cuantificar con CoverM 0.6.1.** Cada BAM se procesó con identidad mínima de 95% y dos cortes de longitud alineada: 75% y 90%. Se solicitaron `count`, `mean`, `covered_bases`, `length` y `relative_abundance`. Se excluyeron alineamientos suplementarios; `--min-covered-fraction 0` conservó inicialmente todas las mediciones y `--contig-end-exclusion 0` evitó excluir bases adicionales de los extremos de los contigs.
6. **Derivar cobertura y proporciones.** Se calculó la fracción cubierta usando la longitud canónica del MAG y la proporción de lecturas usando el total filtrado de la muestra. Los umbrales de ≥10% y ≥50% de longitud cubierta se aplicaron después, por MAG y muestra.
7. **Agregar por taxonomía.** Se sumaron las métricas de representantes que comparten el mismo linaje completo, desde dominio hasta especie. Las asignaciones incompletas se conservaron como `unclassified` dentro de su linaje ancestral. La taxonomía es la del representante y no se transfiere automáticamente a todos los miembros de su clúster.
8. **Auditar independientemente.** Se verificaron las huellas de 1,633 archivos y se reconstruyeron las 98 matrices a partir de las 102 salidas originales de CoverM. Se completaron 4,568 controles, con las observaciones de precisión numérica y taxonomía descritas abajo.

El piloto CC3_2 fue validado y reutilizado; las otras 50 muestras se procesaron secuencialmente. La ejecución completa terminó el **8 de diciembre de 2026 a las 05:57:54, CDMX**, después de **13 h 02 min 44 s**. No se repitió el mapeo durante la documentación del código.

## Cómo interpretar las abundancias

| Medida | Qué representa |
| --- | --- |
| Conteo (`count`) | Lecturas individuales que superan los filtros y se asignan al MAG; no pares ni células |
| Cobertura media (`mean`) | Profundidad media de alineamiento sobre el MAG |
| Fracción cubierta (`covered_fraction`) | Bases del MAG cubiertas por al menos una lectura / longitud total del MAG |
| Porcentaje de lecturas (`read_fraction_of_input_pct`) | 100 × conteo del MAG / total de lecturas filtradas de la muestra |
| Abundancia relativa de CoverM (`relative_abundance_pct`) | Estimación basada en cobertura media, escalada por la fracción de lecturas reclutadas; no es el porcentaje directo de lecturas |
| Indicadores `detected_breadth10` y `detected_breadth50` | Cumplimiento de un umbral operativo de cobertura; no presencia biológica validada |

Los porcentajes retenidos después del corte de fracción cubierta **no se renormalizan a 100%**. Un cero por el corte de cobertura significa que el MAG no cumple ese criterio en la muestra. Una muestra faltante o fallida detiene la construcción de la matriz y nunca se reemplaza por una columna de ceros.

Los resultados 95/90 se conservaron como referencia para revisión y los 95/75 como sensibilidad. Con 95/90, el reclutamiento medio fue **31.49% de las lecturas por metagenoma** y hubo **281.76 MAGs por muestra**, en promedio, con al menos 50% de su longitud cubierta. La media por muestra da el mismo peso a cada metagenoma; no equivale a dividir las sumas de todo el proyecto.

## Código disponible y reproducción

Los archivos [05_cuantificar_MAGs_51.py](scripts/05_cuantificar_MAGs_51.py) y [pilot_core.py](scripts/pilot_core.py) son copias exactas de los utilizados en la ejecución. Este último contiene la preparación de referencia, el piloto corregido, el mapeo, la validación de BAM y las llamadas a CoverM. [06_auditar_matrices_MAGs.py](scripts/06_auditar_matrices_MAGs.py) es el auditor posterior. Las huellas de los tres archivos están en [code_sha256.tsv](provenance/code_sha256.tsv).

Los comandos completos para **repetir únicamente la auditoría** y para **iniciar deliberadamente una nueva ejecución en el servidor original** están en [README.md](README.md). El auditor necesita el archivo `revision_coverm_51.tar.gz`, Python, NumPy y pandas; no necesita BAM ni volver a ejecutar CoverM. Para el mapeo sí se requieren los datos originales, el paquete de insumos congelados y el piloto validado. Esos archivos no se incorporan al repositorio ni se afirma que ya formen parte del paquete de datos del manuscrito.

El código histórico comprueba versiones, rutas y hashes específicos del proyecto. No basta con clonar el repositorio para repetir el procesamiento desde FASTQ. Los lanzadores shell que prepararon las carpetas no están incluidos; se documentan los comandos equivalentes de preparación para el paso 05. Las salidas conservan el número del script y la fecha/hora en el nombre de la carpeta.

## Controles y límites

Los BAM incluyen las lecturas sin alineamiento para conservar el denominador de secuenciación. No se exigió MAPQ mínimo ni que ambos extremos formasen un par correctamente alineado; por ello, un alineamiento primario puede seguir siendo ambiguo entre genomas similares. Los conteos por MAG no se deben dividir entre dos para convertirlos en pares.

La auditoría verifica las tablas y evidencias registradas. El archivo de revisión no contiene BAM, FASTQ, FASTA ni los JSON originales de fastp, y no sustituye una nueva lectura de esos archivos. Los resultados del piloto se cotejan con su resumen y tablas reutilizados.

En cuatro salidas, la suma de conteos por MAG difiere del total del log en una o dos lecturas. Las diferencias son compatibles con la conversión interna de los conteos grandes a `f32` en CoverM 0.6.1. Se conservan los valores originales y se documenta el margen numérico; no se asignan correcciones arbitrarias a un MAG.

Persisten **cinco clústeres con discrepancias taxonómicas** entre miembros y representante. Solo **20 representantes tienen especie asignada**; las filas restantes de la matriz a nivel de especie incluyen linajes sin resolver. Por tanto, el número de filas no debe interpretarse como número de especies identificadas.

La futura comparación con Kaiju requiere armonizar linajes y comprobar si sus conteos corresponden a lecturas o a pares. La abundancia basada en cobertura de CoverM y el porcentaje de clasificación de Kaiju no son medidas directamente intercambiables. La cuantificación de MAGs tampoco demuestra actividad, viabilidad ni efectos causales de la restauración.
