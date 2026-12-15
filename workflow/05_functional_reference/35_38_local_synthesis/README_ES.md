# Semejanza con el sedimento conservado de la misma localidad y profundidad

Este módulo reproduce la comparación entre ambiente, composición de especies, MAGs y potencial funcional. Parte de matrices cuantificadas y metadatos de una campaña. Usa 51 horizontes de 17 perfiles. Cada perfil aporta 5, 20 y 40 cm. La referencia es el único perfil conservado secuenciado en cada localidad.

## Ejecución

Desde la carpeta de este módulo, usa Python 3.12 sin optimización y la base de zonas horarias del sistema. La ejecución de referencia usó Python 3.12.16. El entorno necesita las versiones de [requirements.txt](requirements.txt). Para reproducir la tipografía de la figura instala Lato. Si no está disponible, el gráfico usa DejaVu Sans.

```bash
python3.12 -m venv "$HOME/.venvs/restauracion-local"
source "$HOME/.venvs/restauracion-local/bin/activate"
python -m pip install -r requirements.txt

# Sustituye las dos rutas por los directorios privados correspondientes.
entradas=/ruta/a/paquetes_privados
salida=/ruta/a/corrida_nueva

python run_all.py --inputs "$entradas" --check-inputs
python run_all.py --inputs "$entradas" --out "$salida"
```

El primer comando de validación es opcional. La corrida completa repite el control de entradas, ejecuta las cuatro etapas en orden, verifica sus resultados y produce la figura. El programa requiere una carpeta de salida **nueva**. Una vez instalado el entorno, el cálculo funciona sin conexión. No se necesita una anotación KO/Pfam por MAG.

## Entradas privadas

Coloca estos tres ZIP en el mismo directorio. También puedes extraerlos conservando exactamente las rutas de [inputs.json](inputs.json). Un ZIP presente tiene prioridad sobre sus archivos extraídos. No se ejecuta código de los paquetes.

| Paquete | Archivos leídos | Uso |
| --- | --- | --- |
| 35_Analisis_reproducible.zip | 12 en entradas/31 y entradas/32 | Matrices de reclutamiento de MAGs, conteos de pares por especie de Kaiju, taxonomía y metadatos. Las dos tablas previas de clasificación se usan solo para comprobar la reproducción de 31 y 32. |
| 37_Analisis_reproducible.zip | 2 en 37_Convergencia_integrada/insumos | Conteos fraccionarios y abundancias por kilobase de Pfam con consenso completo. |
| 38_Analisis_reproducible.zip | 15 en 38_Procesos_funcionales/insumos | Matrices de KO, patrones de anotación, referencias, reglas de los conjuntos de marcadores, cobertura documental y manifiesto original. |

Las 29 entradas se comprueban con SHA-256 antes del cálculo. Las dos copias de los metadatos deben coincidir. Los mismos conteos y metadatos se reutilizan donde corresponde. Los insumos de 36 proceden de las matrices de 35 y de dos tablas generadas por 35. No se necesita el ZIP 36. Las etapas 37 y 38 reciben las tablas intermedias de la misma ejecución, sin tomar resultados previos de los ZIP. Los manifiestos de cada etapa cotejan también las huellas de esas tablas. Un cambio de serialización, compresión o redondeo puede producir una huella diferente aun con valores muy próximos. En ese caso revisa las versiones y el archivo indicado antes de interpretar resultados.

## Qué mide cada etapa

| Código | Pregunta y datos | Contraste |
| --- | --- | --- |
| [35](35/35_respuestas_locales.py) | ¿Qué proporciones de taxones o MAGs muestran un orden local? | Pruebas bilaterales exactas de Jonckheere–Terpstra sobre razones en escala log₂ respecto de la referencia. Ajuste de Benjamini–Hochberg por catálogo y estrato. La selección por abundancia y respaldo técnico sirve para describir ejemplos. |
| [36](36/36_ambiente_respuestas.py) | ¿Se parecen las diferencias químicas individuales y las diferencias microbianas respecto de la referencia? | Se comparan las desviaciones absolutas y las distancias de comunidad. Las 25 asociaciones exploratorias tienen su propia corrección de Holm. |
| [37](37/37_convergencia_integrada.py) | ¿Coincide el orden de semejanza entre matrices? | Se calcula la media de nueve correlaciones de Spearman dentro de localidad y profundidad. Se enumeran las 3,456 correspondencias posibles entre perfiles completos en restauración, dentro de localidad. Se corrigen seis pruebas bilaterales con Holm. [El contraste por pares](37/control_pares37.py) excluye las referencias y usa una familia de pruebas separada. [Los diagnósticos](37/diagnostico37.py) evalúan variantes de escala, cobertura y tratamiento de ceros. |
| [38](38/38_procesos_locales.py) | ¿Los conjuntos de marcadores individuales se acercan al valor conservado? | Se compara la magnitud del log₂ de la razón entre medias geométricas normalizadas. Se enumeran 86,400 asignaciones distintas de los estadios a perfiles completos manteniendo fija la referencia, con ajuste de Holm para 17 conjuntos. |

En la etapa 37 se usan los 11 perfiles en restauración (Temprano, Intermedio y Avanzado). En la prueba ordinal de 38 se añaden los tres Degradados. Los dos perfiles Intermedios de Carmen y los dos de Cozumel conservan sus identidades. La permutación mantiene unidos los tres horizontes de cada perfil. Los contrastes Avanzado frente a Degradado son descriptivos. No representan una evolución temporal ni nueve réplicas independientes.

La entrada de Kaiju cuenta pares con asignación a especie. Los MAGs cuentan lecturas individuales reclutadas. Las matrices de KO y Pfam representan dos anotaciones funcionales de las mismas muestras. La representación de marcadores en el ADN de la comunidad no permite inferir qué MAG porta una función, si se expresa o a qué tasa ocurre un proceso.

## Resultados y trazabilidad

El directorio de salida contiene carpetas numeradas 35–38 con la hora de Ciudad de México, registros por script y un archivo run_summary.json que se escribe al terminar las comprobaciones. Contiene las rutas relativas y las huellas SHA-256 de 81 productos numéricos y las dos versiones de la figura. Los informes y exploradores auxiliares quedan fuera de esta ejecución. Conserva los datos y resultados por muestra en un directorio privado fuera de Git.

| Elemento del manuscrito | Fuente |
| --- | --- |
| Tendencias individuales y ejemplos descriptivos | 35, tablas 01, 04 y 06 |
| Salinidad y otras variables | 36, tablas 06 y 08 |
| Concordancia entre perfiles y control sin referencia | 37, tablas 09, 12, 17, 21 y 23 |
| Orden por estadio y contrastes locales | 37, tablas 15, 16 y 24 |
| Niveles relativos de marcadores y sensibilidad | 38, tablas 02, 07, 11 y 12 |
| Coincidencias exploratorias y límites de asignación | 38, tablas 19–22 |

### Figura 3 del documento de trabajo

[figura.py](figura.py) lee exclusivamente las tablas de 37 y 38. Genera figura/Conserved_reference.png a 600 ppp y figura/Conserved_reference.pdf en formato vectorial. Puedes repetir solo la figura desde una corrida terminada usando un destino nuevo.

```bash
python figura.py --a37 "$salida"/37_convergencia_integrada_*[0-9] \
  --a38 "$salida"/38_procesos_locales_*[0-9] --out "$salida/figura_revision"
```

- **A.** Los puntos muestran la media de las correlaciones locales. Los segmentos abarcan el estimador principal y los escenarios de sensibilidad de las tablas 21 y 23 de la etapa 37. La última columna cuenta los estratos con correlación positiva. Los valores P se ajustan para las seis pruebas principales. Los segmentos no son intervalos de confianza.
- **B.** La reducción porcentual de la distancia a Conservado (C) en Avanzado (A) respecto de Degradado (D) es 100 × [1 − d(A,C)/d(D,C)]. Los valores positivos indican mayor semejanza de A. Un asterisco indica cambio de dirección en alguna variante. Cada matriz se compara con su propia línea de base. La química combina salinidad, pH, potencial redox, sulfuro y nitrógeno amoniacal.
- **C.** Las barras cuentan los 17 conjuntos de marcadores evaluables en las 51 muestras. Verde y naranja indican, respectivamente, menor y mayor distancia en A bajo las cinco cuantificaciones. Gris indica una dirección variable. Estos recuentos no aplican el margen exploratorio de 0.80–1.25.

### Pruebas

`python -B 35/pruebas35.py -v` ejecuta las pruebas con datos simulados. La corrida completa ejecuta además las pruebas de 36, 37 y 38 sobre los datos producidos. Estas reconstruyen las correlaciones, los ajustes por multiplicidad, la enumeración de asignaciones y la clasificación de marcadores. El PDF puede variar en los metadatos de creación. Para verificar su apariencia se puede comparar la página renderizada con las mismas fuentes.

### Figuras suplementarias S9 y S10

Después de la corrida principal, ejecuta [supplementary_figures.py](supplementary_figures.py) con un directorio de destino nuevo.

```bash
python supplementary_figures.py --a35 "$salida"/35_respuestas_locales_*[0-9] \
  --a36 "$salida"/36_ambiente_respuestas_*[0-9] --out "$salida/suplemento"
```

El programa verifica los perfiles por estadio y la referencia en cada panel. Para S9 toma las distancias de la tabla 01 de la etapa 36. Para S10 selecciona los seis ejemplos del manuscrito por identificador, localidad y profundidad. Lee los perfiles de la tabla 10 de la etapa 35 y coteja las 24 medias de estadio con la tabla 04. Escribe Figure_S9 y Figure_S10 en PDF vectorial y PNG de 600 ppp. El documento conserva las imágenes originales. Las figuras regeneradas mantienen los datos, las escalas y el orden de los paneles, con ligeras diferencias tipográficas. Los ejemplos son descriptivos y no validan especies indicadoras.
