# Modelo 1-D transiente de almacenamiento de hidrógeno por adsorción en carbón activado

## 1. Descripción del sistema físico

Este proyecto implementa un modelo transiente unidimensional en coordenadas radiales para simular la carga de un estanque cilíndrico de hidrógeno que contiene un lecho de carbón activado. El sistema reproduce el modelo de Conradie [1], que desarrolla un ciclo de carga, almacenamiento y descarga para dicho lecho. La implementación se realiza en Julia mediante el paquete `HydrogenAdsorption.jl` y se resuelve como un sistema de ecuaciones diferenciales algebraicas (DAE).

![Figura del sistema físico (elaboración propia)](figs_informe/Esquema_sistema_fisico.png)

### 1.1. Geometría

El estanque se representa como un cilindro de longitud \(L\), radio interno \(R_T\) y pared de espesor \(e\).

El área lateral interna es:

\[
A_i = 2\pi R_T L
\]

El área lateral externa es:

\[
A_o = 2\pi (R_T+e)L
\]

### 1.2. Fases

El hidrógeno se encuentra presente en dos fases:

- **Fase gaseosa:** hidrógeno presente en los espacios vacíos del lecho.
- **Fase adsorbida:** hidrógeno retenido en el carbón activado.

La masa total almacenada corresponde a la suma de ambas contribuciones:

\[
m_{\mathrm{H_2,total}}
=
m_{\mathrm{H_2,gas}}
+
m_{\mathrm{H_2,ads}}
\]

## 2. Supuestos

1. El modelo es unidimensional en la dirección radial.
2. Se asume equilibrio local de adsorción, calculado mediante la isoterma de Dubinin–Astakhov.
3. La presión es una variable global y uniforme en todo el sistema para cada instante de tiempo.
4. La densidad del gas depende de la posición radial y se calcula en cada nodo.
5. La pared presenta una dinámica térmica propia y su temperatura se calcula mediante un balance de energía que considera la conducción de calor.
6. Las propiedades físicas se consideran constantes.
7. El caudal másico de alimentación de hidrógeno es constante.

## 3. Parámetros

Se utilizan los parámetros definidos por Conradie et al. en su código [1].

### 3.1. Variables del modelo

| Variable | Símbolo | Unidad | Descripción |
|---|---|---|---|
| Temperatura del lecho | \(T_i\) | K | Temperatura en el nodo radial \(i\) |
| Cantidad adsorbida | \(n_{a,i}\) | mol/kg | Cantidad de hidrógeno adsorbido por unidad de masa de adsorbente en el nodo \(i\) |
| Densidad gaseosa | \(\rho_i\) | kg/m³ | Densidad del hidrógeno en el nodo \(i\) |
| Densidad gaseosa media | \(\bar{\rho}\) | kg/m³ | Variable global que representa la densidad media del gas |
| Presión | \(P\) | Pa | Presión global del estanque |
| Temperatura de pared | \(T_{\mathrm{wall}}\) | K | Temperatura media de la pared |

### 3.2. Parámetros físicos

| Parámetro | Símbolo | Valor | Unidad |
|---|---|---:|---|
| Densidad del adsorbente | \(\rho_s\) | 517.6 | kg/m³ |
| Capacidad calorífica del adsorbente | \(c_s\) | 825 | J/(kg·K) |
| Masa de adsorbente | \(m_s\) | 0.671 | kg |
| Conductividad térmica del adsorbente | \(k_s\) | 0.646 | W/(m·K) |
| Porosidad del lecho | \(\varepsilon_b\) | 0.49 | — |
| Capacidad calorífica del hidrógeno a presión constante | \(c_p\) | 14700 | J/(kg·K) |
| Capacidad calorífica del hidrógeno a volumen constante | \(c_v\) | 10134 | J/(kg·K) |
| Masa molar del hidrógeno | \(M_{\mathrm{H_2}}\) | \(2.0159\times10^{-3}\) | kg/mol |
| Constante universal de los gases | \(R\) | 8.314 | J/(mol·K) |
| Conductividad térmica del hidrógeno | \(k_g\) | 0.206 | W/(m·K) |
| Caudal másico de entrada | \(\dot{m}_{\mathrm{in}}\) | \(2.023\times10^{-5}\) | kg/s |
| Temperatura de alimentación | \(T_{\mathrm{H_2}}\) | 297.6 | K |
| Temperatura ambiente | \(T_{\mathrm{air}}\) | No especificado | K |

La conductividad térmica efectiva del lecho se calcula mediante:

\[
k_{\mathrm{eff}}
=
k_s(1-\varepsilon_b)+k_g\varepsilon_b
\]

## 4. Modelo matemático

### 4.1. Isoterma de adsorción

El equilibrio de adsorción se modela mediante una isoterma modificada de Dubinin–Astakhov (MDA). Sus parámetros son:

| Parámetro | Símbolo | Valor | Unidad |
|---|---|---:|---|
| Capacidad límite de adsorción | \(n_0\) | 71.6 | mol/kg |
| Presión característica | \(p_0\) | 1470 | MPa |
| Parámetro energético | \(\alpha\) | 3080 | J/mol |
| Parámetro térmico | \(\beta\) | 18.9 | J/(mol·K) |
| Exponente de la isoterma | \(m\) | 2 | — |

### 4.2. Balance global de masa

La acumulación de hidrógeno en fase gaseosa considera la corriente de entrada y la transferencia de masa hacia la fase adsorbida:

\[
\frac{d\bar{\rho}}{dt}
=
\frac{\dot{m}_{\mathrm{in}}}{V\varepsilon_b}
-
\frac{\rho_s(1-\varepsilon_b)M_{\mathrm{H_2}}}{\varepsilon_b}
\frac{d\bar{n}_a}{dt}
\]

La tasa media de adsorción se obtiene integrando radialmente:

\[
\frac{d\bar{n}_a}{dt}
=
\frac{2}{R_T^2}
\int_0^{R_T}
\frac{\partial n_a}{\partial t}\,r\,dr
\]

La masa de hidrógeno almacenada en fase gaseosa es:

\[
m_{\mathrm{gas}}=\bar{\rho}V\varepsilon_b
\]

La masa de hidrógeno almacenada en fase adsorbida es:

\[
m_{\mathrm{ads}}
=
\bar{n}_a\rho_s(1-\varepsilon_b)VM_{\mathrm{H_2}}
\]

Por lo tanto, la masa total almacenada es:

\[
m_{\mathrm{total}}
=
m_{\mathrm{gas}}+m_{\mathrm{ads}}
\]

### 4.3. Balance de energía del lecho

El balance de energía para cada nodo radial se expresa como:

\[
\frac{dT_i}{dt}
=
\frac{
Q_{\mathrm{cond},i}
+
Q_{\mathrm{ads},i}
+
Q_{\mathrm{in},i}
+
Q_{\mathrm{comp}}
}{
C_{\mathrm{eff},i}
}
\]

La capacidad calorífica efectiva volumétrica se define como:

\[
C_{\mathrm{eff},i}
=
\frac{m_sc_s}{V}
+
\rho_i\varepsilon_b c_p
+
\frac{n_{a,i}m_sM_{\mathrm{H_2}}}{V}c_v
\]

El término de conducción radial se representa mediante:

\[
Q_{\mathrm{cond},i}=A_iT_i-b_i
\]

El término asociado al calor de adsorción es:

\[
Q_{\mathrm{ads},i}
=
\frac{m_s}{V}
\Delta H_{\mathrm{ads},i}
\frac{dn_{a,i}}{dt}
\]

El término asociado a la alimentación de hidrógeno es:

\[
Q_{\mathrm{in},i}
=
\frac{\dot{m}_{\mathrm{in}}}{V}
c_p(T_{\mathrm{H_2}}-T_i)
\]

El término de compresión se expresa como:

\[
Q_{\mathrm{comp}}
=
\varepsilon_b T_\beta\frac{dP}{dt}
\]

### 4.4. Ecuación de estado

El modelo permite utilizar dos ecuaciones de estado: la ecuación de gas ideal y la ecuación de Peng–Robinson.

#### 4.4.1. Gas ideal

La ecuación de estado para el hidrógeno ideal es:

\[
P=\rho\frac{R}{M_{\mathrm{H_2}}}T
\]

#### 4.4.2. Ecuación de Peng–Robinson

La ecuación de Peng–Robinson se implementa en el archivo `peng_robinson.jl`:

\[
P=
\frac{RT}{v-b}
-
\frac{a\alpha(T)}{v^2+2bv-b^2}
\]

donde el volumen específico molar se relaciona con la densidad másica mediante:

\[
v=\frac{M_{\mathrm{H_2}}}{\rho}
\]

Los parámetros de la ecuación son:

\[
a=0.45724\frac{R^2T_c^2}{P_c}
\]

\[
b=0.07780\frac{RT_c}{P_c}
\]

La función de dependencia con la temperatura es:

\[
\alpha(T)=
\left[
1+\kappa\left(1-\sqrt{\frac{T}{T_c}}\right)
\right]^2
\]

donde:

\[
\kappa
=
0.37464+1.54226\omega-0.26992\omega^2
\]

Las propiedades críticas utilizadas para el hidrógeno son:

| Temperatura crítica \(T_c\) (K) | Presión crítica \(P_c\) (MPa) | Factor acéntrico \(\omega\) |
|---:|---:|---:|
| 33.145 | 1.2964 | −0.219 |

La ecuación cúbica para el factor de compresibilidad \(Z\) es:

\[
Z^3-(1-B)Z^2+(A-3B^2-2B)Z
-(AB-B^2-B^3)=0
\]

donde:

\[
A=\frac{a\alpha P}{(RT)^2},
\qquad
B=\frac{bP}{RT}
\]

La variación temporal de la presión se obtiene mediante la regla de la cadena:

\[
\frac{dP}{dt}
=
\left(\frac{\partial P}{\partial\rho}\right)_T
\frac{d\bar{\rho}}{dt}
+
\left(\frac{\partial P}{\partial T}\right)_\rho
\frac{d\bar{T}}{dt}
\]

El parámetro \(T_\beta\) se define como:

\[
T_\beta
=
\frac{T}{\rho}
\frac{
\left(\frac{\partial P}{\partial T}\right)_\rho
}{
\left(\frac{\partial P}{\partial\rho}\right)_T
}
\]

Para el caso de gas ideal, \(T_\beta=1\).

### 4.5. Condiciones de borde y modelo de pared

En el centro del estanque se aplica una condición de simetría radial. En la interfaz entre el lecho y la pared se utiliza una condición algebraica que iguala la temperatura del último nodo del lecho con la temperatura de la pared.

La pared se modela mediante una ecuación diferencial propia que considera su capacidad de almacenamiento de energía y los intercambios de calor:

\[
\frac{dT_{\mathrm{wall}}}{dt}
=
\frac{
Q_{\mathrm{bed}}-Q_{\mathrm{wall}}
}{
m_{\mathrm{wall}}c_{\mathrm{wall}}
}
\]

donde:

- \(Q_{\mathrm{bed}}\) representa el intercambio térmico entre el lecho y la pared.
- \(Q_{\mathrm{wall}}\) representa la transferencia de calor desde la pared hacia el ambiente.
- \(m_{\mathrm{wall}}\) es la masa de la pared.
- \(c_{\mathrm{wall}}\) es su capacidad calorífica específica.

## 5. Formulación del sistema DAE

El sistema se implementa mediante la función `adsorption!` y se formula como un sistema de ecuaciones diferenciales algebraicas:

\[
\boxed{F(t,u,\dot{u})=0}
\]

El vector de variables del sistema es:

\[
u=
\begin{bmatrix}
T_1,\ldots,T_{n_r},
n_{a,1},\ldots,n_{a,n_r},
\bar{\rho},
P,
\rho_1,\ldots,\rho_{n_r},
T_{\mathrm{wall}}
\end{bmatrix}^{\mathsf T}
\]

Las variables diferenciales y algebraicas se encuentran acopladas mediante los balances de masa y energía, la isoterma de adsorción, la ecuación de estado y las condiciones de borde.

## 6. Método numérico

La dirección radial se discretiza mediante una malla cuya separación entre nodos se define como:

\[
\Delta r=
\left(\frac{1}{2}\right)^{K_{\mathrm{DR}}}0.0025
\]

Para el caso base:

\[
K_{\mathrm{DR}}=2
\]

El número de nodos se determina mediante la matriz `coefficient_matrix`.

El sistema DAE se resuelve utilizando IDA, del paquete SUNDIALS. Los parámetros numéricos del caso base son:

| Parámetro | Valor |
|---|---:|
| Solver lineal | `LapackDense` |
| Tolerancia relativa | \(10^{-6}\) |
| Tolerancia absoluta | \(10^{-8}\) |
| Intervalo de almacenamiento de resultados | 1 s |
| Tiempo final de simulación | 1042 s |

Una vez resuelto el sistema, se obtienen las siguientes variables:

- Temperatura radial del lecho.
- Cantidad adsorbida en cada nodo radial.
- Densidad gaseosa en cada nodo radial.
- Densidad media global del gas.
- Presión del estanque.
- Temperatura de la pared.

## 7. Resumen de parámetros y variables

| Símbolo | Descripción | Unidad |
|---|---|---|
| \(A_i\) | Área lateral interna del estanque | m² |
| \(A_o\) | Área lateral externa del estanque | m² |
| \(a\) | Parámetro de atracción de Peng–Robinson | Según la convención de la ecuación de estado |
| \(b\) | Covolumen de Peng–Robinson | Según la convención de la ecuación de estado |
| \(c_p\) | Capacidad calorífica del hidrógeno a presión constante | J/(kg·K) |
| \(c_v\) | Capacidad calorífica del hidrógeno a volumen constante | J/(kg·K) |
| \(c_s\) | Capacidad calorífica del adsorbente | J/(kg·K) |
| \(c_{\mathrm{wall}}\) | Capacidad calorífica de la pared | J/(kg·K) |
| \(e\) | Espesor de la pared | m |
| \(k_{\mathrm{eff}}\) | Conductividad térmica efectiva del lecho | W/(m·K) |
| \(k_g\) | Conductividad térmica del hidrógeno | W/(m·K) |
| \(k_s\) | Conductividad térmica del adsorbente | W/(m·K) |
| \(k_{\mathrm{wall}}\) | Conductividad térmica de la pared | W/(m·K) |
| \(L\) | Longitud del estanque | m |
| \(m_s\) | Masa de adsorbente | kg |
| \(m_{\mathrm{gas}}\) | Masa de hidrógeno gaseoso | kg |
| \(m_{\mathrm{ads}}\) | Masa de hidrógeno adsorbido | kg |
| \(m_{\mathrm{total}}\) | Masa total de hidrógeno almacenado | kg |
| \(m_{\mathrm{wall}}\) | Masa de la pared | kg |
| \(M_{\mathrm{H_2}}\) | Masa molar del hidrógeno | kg/mol |
| \(n_a\) | Cantidad adsorbida por unidad de masa de adsorbente | mol/kg |
| \(n_r\) | Número de nodos radiales | — |
| \(P\) | Presión del estanque | Pa |
| \(Q\) | Término de transferencia de calor, según la definición del modelo | W o W/m³ |
| \(R\) | Constante universal de los gases | J/(mol·K) |
| \(R_T\) | Radio interno del estanque | m |
| \(T\) | Temperatura del lecho | K |
| \(T_{\mathrm{air}}\) | Temperatura ambiente | K |
| \(T_{\mathrm{H_2}}\) | Temperatura de alimentación del hidrógeno | K |
| \(T_{\mathrm{wall}}\) | Temperatura media de la pared | K |
| \(T_c\) | Temperatura crítica del hidrógeno | K |
| \(T_\beta\) | Parámetro asociado a la compresión del gas | K, según su definición |
| \(U\) | Coeficiente de transferencia de calor externo | Debe verificarse según la formulación |
| \(V\) | Volumen interno del estanque | m³ |
| \(\dot{m}_{\mathrm{in}}\) | Caudal másico de hidrógeno de entrada | kg/s |
| \(\rho\) | Densidad del hidrógeno gaseoso | kg/m³ |
| \(\rho_s\) | Densidad del adsorbente | kg/m³ |
| \(\bar{\rho}\) | Densidad media global del gas | kg/m³ |
| \(\varepsilon_b\) | Porosidad del lecho | — |
| \(\Delta H_{\mathrm{ads}}\) | Calor isostérico de adsorción, según la convención de la implementación | J/mol |
| \(\varepsilon_b\) | Porosidad del lecho | — |
| \(\omega\) | Factor acéntrico del hidrógeno | — |
| \(\alpha(T)\) | Función de temperatura de Peng–Robinson | — |
| \(Z\) | Factor de compresibilidad | — |
| \(\kappa\) | Parámetro de Peng–Robinson dependiente del factor acéntrico | — |
| \(p_0\) | Presión característica de la isoterma MDA | MPa |
| \(n_0\) | Capacidad límite de adsorción | mol/kg |
| \(\alpha\) | Parámetro energético de la isoterma MDA | J/mol |
| \(\beta\) | Parámetro térmico de la isoterma MDA | J/(mol·K) |
| \(m\) | Exponente de la isoterma MDA | — |

## Referencias

[1] Kieraan, & Felipe Huerta. (2026). Kieraan/HydrogenAdsorption.jl: v1.1.0 (Version v1.1.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.22769250
