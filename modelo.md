# Modelo 1-D transiente de almacenamiento de hidrógeno por adsorción en carbón activado

## 1. Descripción del sistema físico

Este proyecto implementa un modelo transiente 1-D de forma radial para simular la carga de un estanque cilíndrico de hidrógeno en un lecho de carbón activado. El sistema replica el de Conradie, Blanco y Huerta [1], este desarrolla un ciclo de carga, almacenamiento y descarga para el lecho mencionado. Se implementa en Julia con el paquete HydrogenAdsorption.jl y se resuelve como un sistema de ecuaciones diferenciales algebraicas (DAE).


![Figura del sistema físico (elaboración propia)](figs_informe\Esquema_sistema_fisico.png)

### 1.1. Geometría

El estanque se representa como un cilindro de longitud $L$, radio interno $R_T$ y pared de espesor $e$.

El área lateral interna es:

$$
A_i=2\pi R_T L
$$

El área lateral externa es:

$$
A_o=2\pi(R_T+e)L
$$


### 1.2. Fases

El hidrógeno se encuentra presente en dos fases.

- **Fase gaseosa:** hidrógeno en los espacios vacíos del lecho.
- **Fase adsorbida:** hidrógeno en el carbón activado.

La masa total almacenada corresponde a la suma de ambas contribuciones:

$$
m_{\mathrm{H_2,total}}=m_{\mathrm{H_2,gas}}+m_{\mathrm{H_2,ads}}
$$


## 2. Supuestos

1. Modelo unidimensional radial
2. Equilibrio local de adsorción: se calcula con la isoterma D-A
3. Presión global, aplica a todo el sistema para cada instante de tiempo.
4. Densidad gaseosa radial, se calcula en cada nodo radial
5. Pared dinámica: la temperatura de la pared se calcula aparte considerando solo conducción.
6. Propiedades físicas constantes.
7. Alimentación de hidrógeno constante

## 3. Parámetros
Se utilizaron los parámetros de Conradie en su código [1]

**Variables del modelo**

| Variable | Símbolo | Unidad | Descripción |
|---|---|---|---|
| Temperatura del lecho | $T_i$ | K | Temperatura en el nodo $i$ |
| Cantidad adsorbida | $n_{a,i}$ | mol/kg | fase adsorbida |
| Densidad gaseosa | $\rho_i$ | kg/m^3 | Densidad del hidrógeno en el nodo $i$ |
| Densidad gaseosa media | $\bar{\rho}$ | kg/m^3 | Variable global |
| Presión | $P$ | Pa | Presión global |
| Temperatura de pared | $T_{\mathrm{wall}}$ | K | Temperatura media de la pared |

**Parámetros**

| Parámetro | Símbolo | Valor | Unidad |
|---|---|---:|---|
| Densidad del adsorbente | $\rho_s$ | 517.6 | kg/m^3 |
| Capacidad calorífica del adsorbente | $c_s$ | 825 | J/(kg K) |
| Masa de adsorbente | $m_s$ | 0.671 | kg |
| Conductividad térmica del adsorbente | $k_s$ | 0.646 | W/(m K) |
| Porosidad del lecho | $\varepsilon_b$ | 0.49 | — |
| Capacidad calorífica del hidrógeno a presión constante | $c_p$ | 14700 | J/(kg K) |
| Capacidad calorífica del hidrógeno a volumen constante | $c_v$ | 10134 | J/(kg K) |
| Masa molar del hidrógeno | $M_{\mathrm{H_2}}$ | $2.0159\times10^{-3}$ | kg/mol |
| Constante universal de los gases | $R$ | 8.314 | J/(mol K) |
| Conductividad térmica del hidrógeno | $k_g$ | 0.206 | W/(m K) |
| Caudal másico de entrada | $\dot m_{\mathrm{in}}$ | $2.023\times10^{-5}$ | kg/s |
| Temperatura de alimentación | $T_{\mathrm{H_2}}$ | 297.6 | K |
| Temperatura ambiente |

La conductividad térmica efectiva del lecho se calcula mediante:

$$
k_{\mathrm{eff}}=k_s(1-\varepsilon_b)+k_g\varepsilon_b
$$

## 4. Modelo matemático

### 4.1. Isoterma de adsorción

El equilibrio de adsorción se modela mediante una isoterma modificada de Dubinin–Astakhov (MDA). Sus parámetros incluyen $n_0=71.6\ \mathrm{mol/kg}$, $p_0=1470\ \mathrm{MPa}$, $\alpha=3080\ \mathrm{J/mol}$, $\beta=18.9\ \mathrm{J/(mol\,K)}$ y $m=2$. 

### 4.2. Balance global de masa

La acumulación de hidrógeno gaseoso considera la corriente de entrada y la fase adsorbida:

$$
\frac{d\bar{\rho}}{dt}
=
\frac{\dot m_{\mathrm{in}}}{V\varepsilon_b}
-
\frac{\rho_s(1-\varepsilon_b)M_{\mathrm{H_2}}}{\varepsilon_b}
\frac{d\bar n_a}{dt}
$$

La adsorción media se saca integrnado de forma radial

$$
\frac{d\bar n_a}{dt}
=
\frac{2}{R_T^2}
\int_0^{R_T}\frac{\partial n_a}{\partial t}r\,dr
$$

La masa almacenada se calcula como:

$$
m_{\mathrm{gas}}=\bar{\rho}V\varepsilon_b
$$

$$
m_{\mathrm{ads}}=\bar n_a\rho_s(1-\varepsilon_b)VM_{\mathrm{H_2}}
$$

$$
m_{\mathrm{total}}=m_{\mathrm{gas}}+m_{\mathrm{ads}}
$$

### 4.3. Balance de energía del lecho

$$
\frac{dT_i}{dt}
=
\frac{
Q_{\mathrm{cond},i}
+Q_{\mathrm{ads},i}
+Q_{\mathrm{in},i}
+Q_{\mathrm{comp}}
}{C_{\mathrm{eff},i}}
$$

con:

$$
C_{\mathrm{eff},i}
=
\frac{m_sc_s}{V}
+\rho_i\varepsilon_b c_p
+\frac{n_{a,i}m_sM_{\mathrm{H_2}}}{V}c_v
$$

$$
Q_{\mathrm{cond},i}=A_iT_i-b_i
$$

$$
Q_{\mathrm{ads},i}
=\frac{m_s}{V}\Delta H_{\mathrm{ads},i}
\frac{dn_{a,i}}{dt}
$$

$$
Q_{\mathrm{in},i}
=\frac{\dot m_{\mathrm{in}}}{V}c_p(T_{\mathrm{H_2}}-T_i)
$$

$$
Q_{\mathrm{comp}}
=\varepsilon_bT_\beta\frac{dP}{dt}
$$

### 4.4. Ecuación de estado

El modelo permite cambiar entre ambas ecuaciones de estado:

Para gas ideal:

$$
P=\rho\frac{R}{M_{\mathrm{H_2}}}T
$$

La opción Peng–Robinson se implementa en `peng_robinson.jl`:

#### Peng–Robinson

$$
P=\frac{RT}{v-b}-\frac{a\,\alpha(T)}{v^2+2bv-b^2},\qquad v=\frac{M_{\mathrm{H_2}}}{\rho}
$$

$$
a=0.45724\,\frac{R^2T_c^2}{P_c},\qquad b=0.07780\,\frac{RT_c}{P_c}
$$

$$
\alpha(T)=\left[1+\kappa\left(1-\sqrt{T/T_c}\right)\right]^2,\qquad
\kappa=0.37464+1.54226\,\omega-0.26992\,\omega^2
$$

$$
Z^3-(1-B)Z^2+\left(A-3B^2-2B\right)Z-\left(AB-B^2-B^3\right)=0,\qquad
A=\frac{a\alpha P}{(RT)^2},\quad B=\frac{bP}{RT}
$$

| $T_c$ (K) | $P_c$ (MPa) | $\omega$ |
|---:|---:|---:|
| 33.145 | 1.2964 | −0.219 |

$$
\frac{dP}{dt}=\left(\frac{\partial P}{\partial\rho}\right)_T\frac{d\bar\rho}{dt}+\left(\frac{\partial P}{\partial T}\right)_\rho\frac{d\bar T}{dt}
$$

$$
T_\beta=\frac{T}{\rho}\,\frac{(\partial P/\partial T)_\rho}{(\partial P/\partial\rho)_T}\qquad(T_\beta=1\ \text{para gas ideal})
$$

### 4.5. Condiciones de borde y pared

En el centro del estanque se aplica la condición de simetría. En la interfaz de pared se usa una condición algebraica que iguala la temperatura del último nodo con la temperatura de pared.

La pared se modela mediante a una ecuación externa propia, considerando la conductividad térmica

$$
\frac{dT_{\mathrm{wall}}}{dt}
=
\frac{Q_{\mathrm{bed}}-Q_{\mathrm{wall}}}
{m_{\mathrm{wall}}c_{\mathrm{wall}}}
$$

donde $Q_{\mathrm{bed}}$ representa el intercambio térmico con el lecho y $Q_{\mathrm{wall}}$ la transferencia de calor hacia el ambiente.

## 5. DAE

El sistema se implementa con la función adsorption!

$$
\boxed{
F(t,u,\dot u)=0
}
$$

El vector de variables:

$$
u=
\begin{bmatrix}
T_1,\ldots,T_{n_r},
n_{a,1},\ldots,n_{a,n_r},
\bar\rho,
P,
\rho_1,\ldots,\rho_{n_r},
T_{\mathrm{wall}}
\end{bmatrix}^{\mathsf T}
$$


## 6. Método numérico

El término radial se discretiza mediante a una malla con difernecia entre nodos de:

$$
\Delta r=\left(\frac{1}{2}\right)^{K_{\mathrm{DR}}}0.0025
$$

Con (caso base):

$$
K_{\mathrm{DR}}=2
$$

El número de nodos se determina a partir de coefficient_matrix. El problema se resuelve con IDA de SUNDIALS. Los parámetros son:

| Parámetro | Valor |
|---|---:|
| Solver lineal | LapackDense |
| Tolerancia relativa | $10^{-6}$ |
| Tolerancia absoluta | $10^{-8}$ |
| Intervalo guardado | 1 s |
| Tiempo final | 1042 s |

Después de resolver el sistema, se obtiene la siguiente indformación:

- Temperatura radial del lecho.
- Cantidad adsorbida radial.
- Densidad gaseosa radial.
- Densidad media global.
- Presión del estanque.
- Temperatura de la pared.



## 8. Resumen de parámetros

| Símbolo | Descripción | Unidad |
|---|---|---|
| $A_i$ | Área lateral interna del estanque | m^2 |
| $A_o$ | Área lateral externa del estanque | m^2 |
| $c_p$ | Capacidad calorífica a presión constante | J/(kg K) |
| $c_v$ | Capacidad calorífica a volumen constante | J/(kg K) |
| $c_s$ | Capacidad calorífica del adsorbente | J/(kg K) |
| $e$ | Espesor de la pared | m |
| $k_{\mathrm{eff}}$ | Conductividad térmica efectiva del lecho | W/(m K) |
| $k_g$ | Conductividad térmica del hidrógeno | W/(m K) |
| $k_s$ | Conductividad térmica del adsorbente | W/(m K) |
| $k_{\mathrm{wall}}$ | Conductividad térmica de la pared | W/(m K) |
| $L$ | Longitud del estanque | m |
| $m_s$ | Masa de adsorbente | kg |
| $m_{\mathrm{H_2,gas}}$ | Masa de hidrógeno gaseoso | kg |
| $m_{\mathrm{H_2,ads}}$ | Masa de hidrógeno adsorbido | kg |
| $M_{\mathrm{H_2}}$ | Masa molar del hidrógeno | kg/mol |
| $n_a$ | Cantidad adsorbida por unidad de masa de adsorbente | mol/kg |
| $n_r$ | Número de nodos radiales | — |
| $P$ | Presión del estanque | Pa |
| $Q$ | Término de transferencia de calor por unidad de volumen cuando así lo define el código | W/m^3 |
| $R$ | Constante universal de los gases | J/(mol K) |
| $R_T$ | Radio interno del estanque | m |
| $T$ | Temperatura del lecho | K |
| $T_{\mathrm{air}}$ | Temperatura ambiente | K |
| $T_{\mathrm{H_2}}$ | Temperatura de alimentación del hidrógeno | K |
| $T_{\mathrm{wall}}$ | Temperatura media de la pared | K |
| $U$ | Coeficiente de transferencia de calor externo | W/(m^3 K) |
| $V$ | Volumen interno del estanque | m^3 |
| $\dot m_{\mathrm{in}}$ | Caudal másico de hidrógeno de entrada | kg/s |
| $\rho$ | Densidad del hidrógeno gaseoso | kg/m^3 |
| $\rho_s$ | Densidad del adsorbente | kg/m^3 |
| $\varepsilon_b$ | Porosidad del lecho | — |
| $\Delta H_{\mathrm{ads}}$ | Calor isostérico de adsorción según la convención de la implementación | J/mol |

---

## 11. Referencias

[1] K. Conradie, E. Blanco y F. Huerta, “A realistic one-dimensional heat transfer model of hydrogen charge–discharge cycles in storage tanks with porous adsorbents,” *Journal of Energy Storage*, vol. 183, artículo 125171, 2027. https://doi.org/10.1016/j.est.2026.125171
