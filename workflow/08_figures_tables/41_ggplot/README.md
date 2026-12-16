# 41 · Figuras integradas de restauración

Este es el renderizador final del manuscrito para las Figuras 1–5 y S11–S12. Las figuras de etapas previas permiten auditar las versiones históricas. Este paso lee tablas numéricas sin digitalizar imágenes, recalcular modelos ni volver a seleccionar marcadores.

## Ejecución

En el paquete privado de reproducción, abre la carpeta que contiene 41_figures.R y data. Para trabajar desde V2, usa la carpeta del script y sustituye data por la ruta a la carpeta plana de tablas. El programa requiere una ruta de salida nueva. No necesita acceso a la red.

```sh
Rscript -e 'install.packages(setdiff(c("ggplot2","patchwork","ggrepel","ragg","svglite"),rownames(installed.packages())),repos="https://cloud.r-project.org")'
Rscript 41_figures.R data "41_figures_$(date +%Y%m%d_%H%M%S)"
```

Se probó con R 4.5.0, ggplot2 3.5.1, patchwork 1.3.0, DejaVu Sans y Cairo en Linux. Para las demás versiones véase reference_session.txt. El primer comando es opcional si las dependencias ya están instaladas. En otros entornos la tipografía y el posicionamiento de las etiquetas pueden variar.

## Entradas y trazabilidad

reference_inputs.csv enumera los archivos exactos y sus sumas MD5 para comprobar la identidad de esta entrega. Los datos de estudio se distribuyen por separado. Para reconstruir la carpeta data, copia sin cambiar los nombres los archivos indicados desde las salidas de los siguientes análisis.

| Origen | Archivos | Paneles |
| --- | --- | --- |
| 22 | 22_sediment_* con coordenadas, varianzas y correlaciones | 1, S11A |
| 26 | Taxonomy_* y KO_* de diversidad por perfil, coordenadas, autovalores, hill_adjusted_means, hill_tests, composition_tests y partition_tests finales con 99 999 permutaciones de partición | 2, S12 |
| 37 | Tablas 02, 09, 15, 21, 23 y 24 | 4A y S11C |
| 38 | Tablas 01 y 11 | 3A y 4B |
| 39 | Tablas 06, 07 y 12 | 3C–D |
| Suplemento de datos 1, source_data | profundidad_437_sensibilidades.tsv, variante primary | 3A–B |
| 40E, Suplemento de datos 3 | A_habitat, B_markers, C_depth_means y D_distances | 3B, 5, S11B y S11D |

El archivo de profundidades de la entrega v0.4.0 se usa exclusivamente para los contrastes pareados de los 437 KO. Se verificó la correspondencia de identificadores con 38, las direcciones, los recuentos y el ajuste de Holm. La taxonomía procede del análisis 26 con Kaiju. Los valores de salinidad estandarizados en 37 conservan el cociente de distancias absolutas. El contraste compara parcelas distintas dentro del mismo sitio y horizonte. La salinidad tiene una sola definición. El asterisco de la Figura 4 indica inversión de dirección en los demás contrastes y no significación. La Figura S12 separa las coordenadas globales por profundidad sin estimar ordenaciones nuevas.

## Verificación

Se generan siete PDF vectoriales, siete SVG, siete PNG a 450 ppp, Figure_4A_source.csv, inputs.csv y sessionInfo.txt. El script comprueba los tamaños de las familias, los horizontes, los cambios de dirección y los recuentos antes de terminar. Para cotejar la carpeta de entrada con la utilizada en el manuscrito ejecuta desde aquí

```sh
Rscript -e 'm <- read.csv("reference_inputs.csv"); stopifnot(all(unname(tools::md5sum(file.path("data",m$file))) == m$md5))'
```

El paquete de reproducción empieza en los resultados numéricos. Las matrices completas, los modelos y las definiciones de cada prueba se documentan en los módulos correspondientes de mangrove-restoration-microbiomesV2. Mantén fuera de Git las tablas privadas, las figuras generadas y cualquier carpeta de resultados.

## Elipses de las Figuras 1 y 2

Los contornos descriptivos del 68 % reproducen el criterio de los análisis 23 y 26. Se calculan con la media y la covarianza muestral de las dos coordenadas de cada grupo y el cuantil 0.68 de una distribución chi cuadrada con dos grados de libertad. La función contours comprueba la distancia de Mahalanobis de cada vértice. Se necesitan al menos tres puntos y una covarianza de rango completo.

La Figura 1A agrupa los 17 perfiles por localidad y la 1B por estadio tras retirar las medias de localidad. Las dos ordenaciones de la Figura 2B agrupan los 51 horizontes por estadio. Los horizontes del mismo perfil son pareados. Las elipses describen dispersión bajo un ajuste normal y no constituyen intervalos de confianza ni pruebas de separación. Los paneles por profundidad de S12 conservan las coordenadas sin superponer elipses.
