# 13. Lecturas

[← 12. Formulario](12_formulario.md) · [Índice](../teoria.md) · [Fase 4 · 0. Controlar en un grupo de Lie →](../../fase4_control_geometrico/teoria/00_control_en_grupos.md)

> **Fase 3 · Localización.** Perturbación por la derecha por defecto, $X = \hat X\oplus\delta = \hat X\,\mathrm{Exp}(\delta)$; el RIEKF usa la izquierda, $X = \mathrm{Exp}(\xi)\,\hat X$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$; $SE_2(3)$ $(\rho, \nu, \theta)$. [Convenciones completas](../teoria.md#convenciones).

| sección | lectura principal | complementaria |
|---|---|---|
| [§1](01_eskf.md) ESKF | Solà (2017), cap. 5–7 | Barfoot (2024), cap. 3–4 (repaso de estimación) |
| [§2](02_ekf_se2.md) EKF en $SE(2)$ | Solà, Deray y Atchuthan (2018), sección de aplicaciones | Barfoot (2024), cap. 9 |
| [§3](03_sistemas_afines.md) sistemas afines | Barrau y Bonnabel (2017), §2 | Barrau y Bonnabel (2018) |
| [§4](04_iekf.md) IEKF y SLAM | Barrau y Bonnabel (2017), §3; Barrau y Bonnabel (2015) | Barrau y Bonnabel (2018) |
| [§5](05_puente_linealizacion_exacta.md) puente | Isidori (1995), cap. 4–5 | Barrau y Bonnabel (2017), §2 |
| [§6](06_consistencia_nees.md) NEES | Bar-Shalom, Li y Kirubarajan (2001), §5.4 | — |
| [§7](07_minimos_cuadrados.md) mínimos cuadrados | Dellaert y Kaess (2017), cap. 2 y 7 | Absil, Mahony y Sepulchre (2008), cap. 4; Madsen, Nielsen y Tingleff (2004) |
| [§8](08_pose_graphs.md) pose graphs | Dellaert y Kaess (2017), cap. 2–3 | Barfoot (2024), cap. 9–10 |
| [§9](09_se23.md) $SE_2(3)$ | Barrau y Bonnabel (2017), §5 | Brossard et al. (2022) |
| [§10](10_preintegracion.md) preintegración | Forster et al. (2017) | Brossard et al. (2022); Lupton y Sukkarieh (2012); Barfoot (2024), cap. 9 |
| [§11](11_observadores_so3.md) observadores | Mahony, Hamel y Pflimlin (2008) | — |

Las referencias completas, con enlaces y acceso abierto cuando existe, están en
[BIBLIOGRAFIA.md](../../bibliografia/BIBLIOGRAFIA.md).

**Ruta de lectura sugerida.** Primero Solà (2017), cap. 5, para fijar el ESKF; después los §2–3 de
Barrau y Bonnabel (2017), que son la base teórica de la fase; y por último Forster et al. (2017) y
Brossard et al. (2022) en paralelo, para ver la misma preintegración con errores aditivos y en el
grupo.

![Figura 13](../figuras/13_lecturas.svg)

*Figura 13. Qué lectura cubre cada sección (principal en color intenso, complementaria en claro).*

## Material relacionado

- [Bibliografía completa](../../bibliografia/BIBLIOGRAFIA.md).

---

[← 12. Formulario](12_formulario.md) · [Índice](../teoria.md) · [Fase 4 · 0. Controlar en un grupo de Lie →](../../fase4_control_geometrico/teoria/00_control_en_grupos.md)
