# HydrogenAdsorption (Peng-Robinson)
En este repositorio se modela termodinámicamente la carga de hidrógeno en un tanque cilíndrico. 

![Error del gas ideal en función de la presión de carga](figs_informe/9_sensibilidad_presion.png)

**Tecnología e impacto**

El almacenamiento por adsorción consiste en incorporar moléculas de hidrógeno en la superficie y microporos del carbón activado, aprovechando su naturaleza altamente porosa y elevada superficie específica (trabajando en particular con carbón superactivado AX-21). Sumado a ello, se opera a temperaturas criogénicas (como 77 K) para aprovechar el incremento sustancial en la densidad del fluido [1].

Por un lado, el hidrógeno comprimido requiere presiones elevadas de alrededor de 700 bar [2], lo que exige un alto consumo energético para la compresión; por otro lado, el hidrógeno líquido necesita enfriamiento hasta los 20 K [1, 3], lo que conlleva una fuerte penalización energética por licuefacción junto con pérdidas por evaporación (boil-off) [1]. Por el contrario, la crioadsorción permite alcanzar una alta densidad volumétrica de almacenamiento a presiones moderadas y con un menor consumo energético global [3].

En la gran minería chilena, el consumo de diésel en camiones de extracción (CAEX) representa aproximadamente un 32% de los costos operativos y energéticos (OPEX) [4]. La sustitución de este combustible por hidrógeno verde constituye un avance clave en la estrategia nacional para alcanzar la neutralidad de carbono al año 2050 [4]. En la actualidad se están intentando implementar dichos caminos, la empresa Engie junto a colaboradores busca reemplazar el diésel por celdas de combustible en base a hidrógeno verde en condiciones mineras [5].
Debido a que los camiones CAEX requieren un reabastecimiento rápido (fast-filling) y alta autonomía operacional, el modelamiento de estos sistemas permite obtener información valiosa para optimizar su diseño, mejorar la toma de decisiones y reducir costos de implementación.

**Brecha, modificación y resultados**
El modelo original de Conradie asume gas ideal, lo que no se puede extrapolar a condiciones de operación, la ecuación de estado de Peng-Robinson puede captar de mejor forma el comportamiento en estas condiciones del hidrógeno. En este repositorio se implementa la ecuación de estado mencionada, además, se agrega el término de calor por compresión que faltaba en el código original. Los resultados más relevantes son que a la misma presión final, el gas ideal sobreestima la masa cargada en un  1.5%; a 15 MPa este sube a un 2.7%.

# Archivos nuevos
src/peng_robinson.jl, finite_model_pr.jl, main_pr.jl, outputs_grid_, outputs_sens_, figs_informe/

# Archivos modificados 
src/HydrogenAdsorption.jl


\begin{itemize}
  \item[1]Haberl, V.; Henögl, E. M.; Klopčič, N.; Winkler, F.; Trattner, A. Simulationsmodell zur Adsorptionsspeicherung von Wasserstoff. Elektrotech. Inftech. 2026, 143, 422–434.
  \item[2]Ahluwalia, R. K.; Peng, J. K. Automotive Hydrogen Storage System Using Cryo-Adsorption on Activated Carbon. Int. J. Hydrogen Energy 2009, 34 (13), 5476–5487.
  \item[3]Wu, J. K.; Chen, S.; Yu, M.; Zhang, X. J.; Jiang, L. Techno-Economic Analysis on Low-Temperature and High-Pressure Cryo-Adsorption Hydrogen Storage. Fuel 2025, 381, 133532.
  \item[4]Figueiredo, R. L.; da Silva, J. M.; Arroyo Ortiz, C. E. Green Hydrogen: Decarbonization in Mining - Review. Cleaner Energy Syst. 2023, 5, 100075.
  \item[5]ENGIE Chile. En consorcio con Mining3, ENGIE construye prototipo de hidrógeno verde para vehículos mineros. ENGIE Chile, 23 de febrero de 2022. https://www.engie.cl/en-consorcio-con-mining3-engie-construye-prototipo-de-hidrogeno-verde-para-vehiculos-mineros/.
\end{itemize}



