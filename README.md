# HydrogenAdsorption (Peng-Robinson)
En este repositorio se modela termodinámicamente la carga de hidrógeno en un tanque cilíndrico, esta es una modificación del repositorio main de Conradie (2026). 

![Error del gas ideal en función de la presión de carga](figs_informe/9_sensibilidad_presion.png)

## Tecnología e impacto

El almacenamiento por adsorción consiste en incorporar moléculas de hidrógeno en la superficie y microporos del carbón activado, aprovechando su naturaleza altamente porosa y elevada superficie específica (trabajando en particular con carbón superactivado AX-21). Sumado a ello, se opera a temperaturas criogénicas (como 77 K) para aprovechar el incremento sustancial en la densidad del fluido [1].

Por un lado, el hidrógeno comprimido requiere presiones elevadas de alrededor de 700 bar [2], lo que exige un alto consumo energético para la compresión; por otro lado, el hidrógeno líquido necesita enfriamiento hasta los 20 K [1, 3], lo que conlleva una fuerte penalización energética por licuefacción junto con pérdidas por evaporación (boil-off) [1]. Por el contrario, la crioadsorción permite alcanzar una alta densidad volumétrica de almacenamiento a presiones moderadas y con un menor consumo energético global [3].

En la gran minería chilena, el consumo de diésel en camiones de extracción (CAEX) representa aproximadamente un 32% de los costos operativos y energéticos (OPEX) [4]. La sustitución de este combustible por hidrógeno verde constituye un avance clave en la estrategia nacional para alcanzar la neutralidad de carbono al año 2050 [4]. En la actualidad se están intentando implementar dichos caminos, la empresa Engie junto a colaboradores busca reemplazar el diésel por celdas de combustible en base a hidrógeno verde en condiciones mineras [5].
Debido a que los camiones CAEX requieren un reabastecimiento rápido (fast-filling) y alta autonomía operacional, el modelamiento de estos sistemas permite obtener información valiosa para optimizar su diseño, mejorar la toma de decisiones y reducir costos de implementación.

## Brecha, modificación y resultados
El modelo original de Conradie asume gas ideal, lo que no se puede extrapolar a condiciones de operación, la ecuación de estado de Peng-Robinson puede captar de mejor forma el comportamiento en estas condiciones del hidrógeno. En este repositorio se implementa la ecuación de estado mencionada, además, se agrega el término de calor por compresión que faltaba en el código original. Los resultados más relevantes son que a la misma presión final, el gas ideal sobreestima la masa cargada en un  1.5%; a 15 MPa este sube a un 2.7%.

# Análisis e interpretación de resultados

Se realizón un análisis de grilla para tres casos, grilla fina, normal y grueso, con 143, 72 y 36 nodos respectivamente, además se corrió para los casos de gas ideal y PR, para cada caso se evualuó la presión final en MPa.

| Número de nodos | $P_{\mathrm{final}}$ ideal (MPa) | $P_{\mathrm{final}}$ PR (MPa) | Diferencia relativa PR vs. ideal (%) | Error de conservación (%) |
|---:|---:|---:|---:|---:|
| 36 | 9.3400 | 9.4990 | +1.709 | 1.04 |
| 72 | 9.2616 | 9.4169 | +1.677 | 0.23 |
| 143 | 9.2616 | 9.4170 | +1.677 | 0.23 |

Los resultados muestran una diferencia muy baja en la presión final. Además, el error se encuentra una convergencia en  0.23% de error para 72 nodos, por lo que esta solución es robusta y no se puede atribuir que las diferencias de presión son efecto del cambio de grillas.

Las figuras obtenidas permiten comparar el performance entre el gas idela y PR.

| Variable | Gas ideal | Peng–Robinson | Diferencia relativa o absoluta |
|---|---:|---:|---:|
| Presión final (MPa) | 9.2616 | 9.4169 | +155 kPa (+1.68 %) |
| Temperatura máxima central (K) | 305.13 | 305.50 | +0.37 K |
| Masa en fase gaseosa (g) | 9.226 | 9.078 | −0.149 g (−1.6 %) |
| Masa adsorbida (g) | 11.950 | 12.099 | +0.149 g (+1.2 %) |

La principal diferencia se da en la presión final con un 1.68%. Este comportamiento se explica con la diferencia entre ambos Z, ya que en el caso de Peng-Robinson aumenta a valores mayores a 1 (gráfico 3), por lo que aumentan las fuerzas repulsivas, debido a las altas presiones, esto no puede ser captado por el gas ideal, lo que provoca errores en el cálculo de la presión. También hay diferencias entre el hidrógeno en fase adsorbida y gaseosa, en el caso ideal hay un 1.2% menos de hidrógeno adsorbido, esto tiene sentido, ya que a mayor presión, las isotermas de adsorción suelen verse favorecidas.

Al final de la carga, en el centro del estanque, se obtienen estos valores:

| Modelo | Factor de compresibilidad (Z) | Diferencia relativa respecto de la referencia (%) |
|---|---:|---:|
| Referencia | 1.0556 | 0.00 |
| Peng–Robinson | 1.0324 | −2.2 |
| Gas ideal | 1.0000 | −5.3 |

El modelo de PR mejora el modelamiento en el factor de compresibilidad, reduciendo la diferencia de Z desde un 5.3% a 2.2% con respecto a literatura (CoolProp). No obstante el error obtenido no es menor y sigue subestimando este parámetro en el centro del estanque, que es crítico en la modelación del tanque.


También se busco cuantificar el error que introduce la hipótesis de gas ideal en la estimación de la masa necesaria para alcanzar una presión final determinada. Este análisis es el resultado principal del estudio, ya que la masa almacenada es una de las métricas de interés para evaluar el desempeño de un sistema de almacenamiento de hidrógeno.

Para alcanzar una presión final de 9.2616 MPa, que es el caso base, Peng–Robinson requiere 1026.9 s de carga y con una masa total de 20.78 g, frente a los 21.08 g del modelo ideal.

| Indicador | Resultado |
|---|---:|
| Presión objetivo (MPa) | 9.2616 |
| Tiempo de carga con Peng–Robinson (s) | 1026.9 |
| Masa calculada con Peng–Robinson (g) | 20.78 |
| Masa calculada con gas ideal (g) | 21.08 |
| Diferencia de masa (g) | 0.30 |
| Sobreestimación relativa del modelo ideal (%) | 1.47 |

Por lo que gas ideal sobreestima el tiempo de carga, además, sobreestima la mmasa final, que tiene sentido con el flujo constante inyectado de masa.


Para evaluar la presión de operación, se comparó distintas presiones finales. Los resultados se presentan en la figura 9.

| Presión final del modelo ideal (MPa) | Diferencia relativa de presión PR vs. ideal (%) | Sobreestimación de masa (g) | Sobreestimación relativa de masa (%) |
|---:|---:|---:|---:|
| 4.26 | +0.59 | 0.06 | 0.56 |
| 9.26 | +1.68 | 0.30 | 1.47 |
| 15.00 | +3.33 | 0.84 | 2.74 |

Se puede ver que a mayor presión aumenta la sobreestimación de masa, por lo que el modelo es sensible a este parámetro, a mayor presión también aumenta el error con respecto al gas ideal, ya que esta ecuación de estado no puede captar estas condiciones.

### Conclusión

Los resultados dejan ver que el modelo es independiente de la grilla a partir de 72 nodos, mientras que la ecuación de Peng–Robinson predice una presión final 1.68 % mayor con respecto a la del gas ideal. Mejora la predicción de Z, pero todavía subestima su valor con la referencia de CoolProp. Para una presión objetivo de 9.2616 MPa, gas ideal sobreestima la masa de hidrógeno en un 1.47 %. Este error aumenta con la presión, alcanzando un 2.74 % a 15 MPa, lo que evidencia la alta no idealidad del hidrógeno en estas condiciones. 


## Limitaciones del modelo

El presente estudio tiene las siguientes limitaciones:
1. Modelo 1D: solo se captura la transferencia radial, mientra que el eje axial se obvio para facilidad del modelo
2. Precisión de Peng–Robinson: la ecuación de estado subestima el factor de compresibilidad respecto a CoolProp. Por esto, se podrían evaluar otras ecuaciones de estado o variantes de PR
3. Etapas de operación: el estudio solo consideró a la etapa de carga del estanque y no incluye la descarga ni el almacenamiento como tal.
   
## Trabajo futuro
Para continuar con el estudio se considera lo siguiente:

- Modelación de la descarga y almacenamiento
- Evaluar condiciones criogénicas
- Validación experimental, contrastar los perfiles de presión, temperatura y masa con datos experimentales propios.
- Mejoras de la ecuación de estado, cómo pueden ser parámetros ajustables en PR


# Archivos nuevos
src/peng_robinson.jl, finite_model_pr.jl, main_pr.jl, outputs_grid_, outputs_sens_, figs_informe/

# Archivos modificados 
src/HydrogenAdsorption.jl

# Reproducibilidad

julia version 1.11.6. Descargar el zip o clonar el repositorio

Usar archivos configuración del entorno, Project.toml y Manifest.toml que pertenecen al main de este repositorio.

Para el caso del análisis de sensibilidad de grilla se utilizó K$_{DR}$ = {1,2,3} para PR y Gas Ideal. Paara la sensibilidad de presión se utilizaron multplicadores de 0.5, 1.0 y 1.5 de la masa inyectada, con PR y GI también.

Para correr los archivos usa:

```
julia --project=. main_pr.jl
julia --project=. finite_model_pr.jl
```


# Referencias
1.  Haberl, V.; Henögl, E. M.; Klopčič, N.; Winkler, F.; Trattner, A. Simulationsmodell zur Adsorptionsspeicherung von Wasserstoff. Elektrotech. Inftech. 2026, 143, 422–434.
2.   Ahluwalia, R. K.; Peng, J. K. Automotive Hydrogen Storage System Using Cryo-Adsorption on Activated Carbon. Int. J. Hydrogen Energy 2009, 34 (13), 5476–5487.
3.   Wu, J. K.; Chen, S.; Yu, M.; Zhang, X. J.; Jiang, L. Techno-Economic Analysis on Low-Temperature and High-Pressure Cryo-Adsorption Hydrogen Storage. Fuel 2025, 381, 133532.
4.   Figueiredo, R. L.; da Silva, J. M.; Arroyo Ortiz, C. E. Green Hydrogen: Decarbonization in Mining - Review. Cleaner Energy Syst. 2023, 5, 100075.
5.   ENGIE Chile. En consorcio con Mining3, ENGIE construye prototipo de hidrógeno verde para vehículos mineros. ENGIE Chile, 23 de febrero de 2022. https://www.engie.cl/en-consorcio-con-mining3-engie-construye-prototipo-de-hidrogeno-verde-para-vehiculos-mineros/.
6.   Conradie, K. HydrogenAdsorption.jl; GitHub, 2026. https://github.com/Kieraan/HydrogenAdsorption.jl

#   Declaración de uso de inteligencia artificial

**Herramienta:** Claude Opus 5.5

- Usé IA en este proyecto. 
- Usé IA para escribir, depurar o modificar el código. 
- Usé IA para documentar el código (comentarios, docstrings, instrucciones de ejecución). 
- No usé IA para elaborar el esquema físico (modelo.md). 
- Usé IA para mejorar la estructura o la redacción del texto (uso desaconsejado; detalle abajo).

### Uso en el código: 
Para incoporar cambios, escribir código, corregir el término $c_p$ para que sea congruente con la fase gas, corregir el promedio cilíndrico de la densidad ponderandolo por el volumen    y función de PR, además de agregar el término de compresión que faltaba por incorporar T$\beta$. Además, de generar gráficos para el posterior análisis y se agregó a main_pr.jl. También se utilizó para depurar y utilizar correctamente github y poder incorporar las ramas y correr los archivos de forma correcta.


### Uso en la escritura y el formato

- Estructura sugerida para modelo.md.
- Transcripción a Markdown de las ecuaciones de Peng–Robinson.
- Revisión de la tabla de la sección 3 de README.
- Citar una referencia en ACS.

Esto solo afecto las secciones de README.md y Modelo.md,no afectó directamente la redacción, solo se usó para orden de estructura, para que las tablas se lean correctamente y que tenga sentido la estructura. Los resultados se verificaron un con un visión crítica de la estructura, que tuviera sentido y posteriormente se escribió el resto. En cuanto a las ecuaciones de Peng-Robinson estás son faciles de verificar con el código y literatura debido a la experiencia que poseo en termodinámica, por lo que fue una herramienta útil. Las citas también se pudieron comprobar conociendo la estructura correcta de ACS y rectificando los posibles errores de escritura.
  

### Prompts:

- Dame un esquema para escribri modelo.md
- Dame un pequeño apartado para anotar las ecuaciones de PR.
- Puedes arreglar mi tabla para que sea formato Markdown y se lea. 
- Dame la estructura de la últiama sección del readme, con la información que debo escribir.
- [enlace de ENGIE] cítalo en ACS.
- Dame la lista de prompts que te hice para pedir ayuda del README y Modelo.

### Reflexión:
En general la IA, en especial Claude, sirve mucho para poder generar código en temas que son de conocimiento general, escribe el código y hace buenas anotaciones. También, para soporte en sistemas como git y para depurar código es útil, ya que va directamente a resolver el problema que le planteas. Sin embargo, es importante considerar que por más que siempre se reciba una respuesta, no quiere decir que sea la solución del problema inicial, ahí es cuando entra el criterio del usuario, las respuestas que llegan deben ser verificadas y deben considerar los supuestos y condiciones impuestas. Una limitación clara es que la IA, aún, no puede analizar correctamente el sistema físico, ni el contexto del código base, por lo que tuve que analizar las respuestas y modificar para que sea congruente con el código de Conradie. Otro aspecto importante a considerar es que la IA, suele ser muy general a la hora crear código y crea extensos códigos, por ejemplo se crearon funciones externas que pude unificar, una de mis tareas fue reducirlas para quedarme solo con lo esencial y que sea más conciso y fácil de entender. 

Autor y firma: Jorge Begazo

