PAM50 + ROR (Parker 2009) con normalización 0–100

Este script implementa la clasificación PAM50 y el cálculo de los índices de riesgo de recurrencia ROR-S y ROR-C (según Parker et al., 2009), a partir de una matriz de expresión génica ya transformada a z-scores.

Requsitos de librerías:
pandas
openpyxl

El flujo es:

Lee dos archivos de entrada en Excel:
Un archivo de expresión con z-scores (zscore1593.xlsx por defecto), que contiene una columna con los símbolos de genes y una o varias columnas de muestras.
Un archivo de centroides (Centroids_Parker.xlsx), con los centroides de los subtipos PAM50 (Basal, Her2, LumA, LumB, Normal).

Alinea los genes entre la matriz de expresión y los centroides usando la columna GeneSymbol (o una columna equivalente si tiene otro nombre).

Calcula la correlación de Spearman (ρ) entre cada muestra y cada subtipo PAM50, y a partir de ella la “distancia”:
ρ (Spearman) contra cada subtipo.
distancia = 1 − ρ.

Asigna el subtipo a cada muestra por el criterio de nearest centroid (el subtipo con menor distancia = mayor ρ).

Calcula ROR-S y ROR-C usando los coeficientes reportados por Parker:
ROR-S: combinación lineal de las ρ de Basal, Her2, LumA y LumB.
ROR-C: igual que ROR-S, pero incorporando además el tamaño tumoral (T).

Normaliza ROR-S y ROR-C al rango 0–100:
Por defecto se utilizan rangos teóricos derivados de los coeficientes (asumiendo que las correlaciones pueden ir de −1 a +1).
Opcionalmente, se pueden proporcionar rangos mínimos y máximos basados en otros datos para reescalar los valores.

Exporta un archivo Excel (pam50_ror_0_100.xlsx) con:
Subtipo asignado por muestra.
Correlaciones ρ por subtipo.
Distancias (1 − ρ) por subtipo.
ROR-S y ROR-C en escala original y normalizados 0–100.


El script genera un archivo Excel con una hoja llamada Results.
Cada fila corresponde a una muestra (columna de z-scores) e incluye, entre otras:

Sample: nombre de la columna de la muestra.

Subtype: subtipo PAM50 asignado (Basal, Her2, LumA, LumB o Normal).

T: valor de T usado en ROR-C.

ROR_S, ROR_S_0_100: valor de ROR-S y su versión normalizada a 0–100.

ROR_C, ROR_C_0_100: valor de ROR-C y su versión normalizada a 0–100.

rho_Basal, rho_Her2, rho_LumA, rho_LumB, rho_Normal (cuando aplica).

dist_Basal, dist_Her2, dist_LumA, dist_LumB, dist_Normal (cuando aplica).

Distancias (1 − ρ) por subtipo.

ROR-S y ROR-C en escala original y normalizados 0–100.
