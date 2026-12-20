# 6. Consistencia y NEES

[← 5. Puente: error log-lineal frente a linealización exacta](05_puente_linealizacion_exacta.md) · [Índice](../teoria.md) · [7. Mínimos cuadrados en variedades →](07_minimos_cuadrados.md)

> **Fase 3 · Localización.** Perturbación por la derecha por defecto, $X = \hat X\oplus\delta = \hat X\,\mathrm{Exp}(\delta)$; el RIEKF usa la izquierda, $X = \mathrm{Exp}(\xi)\,\hat X$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$; $SE_2(3)$ $(\rho, \nu, \theta)$. [Convenciones completas](../teoria.md#convenciones).

Un filtro es **consistente** si su covarianza describe bien su error real: ni más pequeña (se cree
más preciso de lo que es) ni mucho mayor (desaprovecha información). La inconsistencia optimista es
la peligrosa: el filtro empieza a ignorar las medidas porque «ya sabe» el estado, y diverge.

## 6.1 El NEES

Con un error $e_k$ de dimensión $n$ y la covarianza $P_k$ que el filtro le asigna, el
**normalized estimation error squared** es

$$
\epsilon_k = e_k^\top P_k^{-1}e_k .
$$

Si el filtro es consistente, $e_k\sim\mathcal N(0, P_k)$ y $\epsilon_k\sim\chi^2_n$, con
$\mathbb E[\epsilon_k] = n$ (ejercicio 3). En simulación conocemos el estado real y podemos
calcularlo. El error debe medirse **en la representación propia de cada filtro**:
$x - \hat x$ para el clásico, $\delta = X\ominus\hat X$ para el ESKF y $\xi = \mathrm{Log}(X\hat X^{-1})$
para el RIEKF. Comparar el NEES de filtros distintos es legítimo porque cada uno mide lo bien que su
propia gaussiana describe su propio error.

## 6.2 Monte Carlo y bandas de confianza

Una sola ejecución es ruidosa. Con $M$ ejecuciones independientes se promedia,
$\bar\epsilon_k = \frac1M\sum_m\epsilon_k^{(m)}$, y $M\bar\epsilon_k\sim\chi^2_{Mn}$. La banda bilateral
al 95 % para $\bar\epsilon_k$ es

$$
\left[\frac{\chi^2_{Mn}(0.025)}{M},\ \frac{\chi^2_{Mn}(0.975)}{M}\right],
$$

por ejemplo $[2.36, 3.72]$ para $n = 3$ y $M = 50$, y $[2.54, 3.50]$ para $M = 100$. Si la curva media se sale por arriba de forma
sistemática, el filtro es optimista (Bar-Shalom, Li y Kirubarajan, 2001, §5.4, es la referencia
clásica de estos tests).

## 6.3 Qué muestran los notebooks

- **Localización con landmarks conocidos** (notebook 04). Con incertidumbre inicial pequeña, los tres
  filtros dan un NEES medio próximo a 3. Con un rumbo inicial muy incierto, ninguno es
  perfectamente consistente al principio, porque la corrección linealiza una rotación grande. El
  clásico es claramente el peor, y el ESKF y el RIEKF coinciden (§2.5). Con $\sigma_\theta(0) = 1$
  rad algunas ejecuciones no se recuperan con ningún filtro: la primera corrección las lleva a una
  solución equivocada.
- **SLAM** (notebook 05). Con el mapa desconocido, el EKF clásico y el ESKF se vuelven optimistas con
  el tiempo, por la observabilidad espuria del rumbo global (§4.4). El RIEKF sin reset permanece
  dentro de la banda, o ligeramente conservador. Su error real, además, es menor.

## 6.4 Consistencia no es precisión

Un filtro puede ser consistente y poco preciso: basta inflar su covarianza. Por eso el NEES se
mira junto al error cuadrático medio (RMSE). Lo deseable es un RMSE bajo y un NEES dentro de la
banda. Y lo que debe preocupar es un NEES alto, porque significa que el filtro sobrevalora su
precisión y, por tanto, pondera mal las medidas futuras.

![Figura 6](../figuras/06_nees.svg)

*Figura 6. Distribución $\chi^2_3$ del NEES de un filtro consistente y banda del 95 % para la media
de $M$ ejecuciones, en función de $M$. Con más ejecuciones la banda se estrecha alrededor de
$n = 3$.*

## Material relacionado

- **Código:** `lielib.ekf_se2.nees`, `errores_y_nees`; `lielib.slam_se2.nees_pose`.
- **Tests:** `test_nees_chi2_medio_con_ruido_pequeno`.
- **Notebooks 04 y 05.**
- **Ejercicio 3**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 5. Puente: error log-lineal frente a linealización exacta](05_puente_linealizacion_exacta.md) · [Índice](../teoria.md) · [7. Mínimos cuadrados en variedades →](07_minimos_cuadrados.md)
