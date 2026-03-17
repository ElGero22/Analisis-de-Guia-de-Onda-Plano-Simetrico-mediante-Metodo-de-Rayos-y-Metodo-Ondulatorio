# Taller 1 — Guía de Onda Plano Simétrico

**Análisis por Método de Rayos y Método Ondulatorio**  
Universidad Nacional de Colombia, Sede Medellín — Curso Fotónica

---

## Descripción

Este script implementa los dos métodos de análisis modal de una guía de onda
plana simétrica estudiados en clase:

- **Parte 1 — Método de Rayos:** resuelve la ecuación de autoconsistencia de
  fase para encontrar los ángulos y los índices efectivos de todos los modos
  guiados TE y TM.
- **Parte 2 — Método Ondulatorio:** resuelve las ecuaciones características
  obtenidas de las condiciones de frontera de Maxwell, y calcula los perfiles
  transversales de campo electromagnético de cada modo.

Al final compara los resultados de ambos métodos y genera las cinco figuras
del reporte.

---

## Parámetros del guía asignado

| Parámetro | Símbolo | Valor |
|-----------|---------|-------|
| Índice del núcleo | `n_co` | 1.5 |
| Índice del revestimiento | `n_cl` | 1.0 |
| Ancho del núcleo | `h` | 1.0 µm |
| Longitud de onda de vacío | `lambda0` | 1.0 µm |
| Apertura numérica | `NA` | 1.1180 |
| Ángulo crítico | `theta_c` | 41.81° |
| Parámetro V | `V` | 3.5124 |

---

## Requisitos

```
python >= 3.8
numpy
scipy
matplotlib
```

Instalar dependencias:

```bash
pip install numpy scipy matplotlib
```

---

## Uso

```bash
python taller1_codigo_ascii.py
```

El script imprime los resultados en consola y guarda las figuras en la
carpeta de trabajo.

---

## Salidas

### Consola

```
PARAMETROS DEL GUIA DE ONDA
  n_co = 1.5,  n_cl = 1.0,  h = 1.0 mum,  lambda0 = 1.0 mum
  NA = 1.118034,  V = 3.512407,  theta_c = 41.810315 deg

METODO DE RAYOS
  TE_0: theta = 75.033682 deg,  neff = 1.44911671,  phi_TE = 69.7278 deg
  TE_1: theta = 59.491495 deg,  neff = 1.29233072,  phi_TE = 47.0699 deg
  TE_2: theta = 43.860369 deg,  neff = 1.03935489,  phi_TE = 14.6783 deg
  TM_0: theta = 72.937111 deg,  neff = 1.43397490,  phi_TM = 79.2237 deg
  TM_1: theta = 55.572800 deg,  neff = 1.23726780,  phi_TM = 62.6468 deg
  TM_2: theta = 42.537806 deg,  neff = 1.01411482,  phi_TM = 18.9445 deg

METODO ONDULATORIO
  TE (par):   neff = 1.44911671,  kappa = 2.433960 mum⁻¹,  gamma = 6.589678 mum⁻¹
  TE (impar): neff = 1.29233072,  kappa = 4.784642 mum⁻¹,  gamma = 5.143464 mum⁻¹
  TE (par):   neff = 1.03935489,  kappa = 6.795553 mum⁻¹,  gamma = 1.780023 mum⁻¹
  TM (par):   neff = 1.46667276,  kappa = 1.975670 mum⁻¹,  gamma = 6.741272 mum⁻¹
  TM (impar): neff = 1.34184403,  kappa = 4.212334 mum⁻¹,  gamma = 5.621767 mum⁻¹
  TM (par):   neff = 1.07031055,  kappa = 6.603132 mum⁻¹,  gamma = 2.397220 mum⁻¹

COMPARACION RAYOS vs. ONDULATORIO
  TE_0: Delta = <0.001%
  TE_1: Delta = <0.001%
  TE_2: Delta = <0.001%
  TM_0: Delta =  2.23%
  TM_1: Delta =  7.79%
  TM_2: Delta =  5.25%
```

### Figuras generadas

| Archivo | Contenido |
|---------|-----------|
| `fig1_rayos.png` | Función de autoconsistencia f(θ, m) para modos TE y TM. Las raíces son los ángulos de los modos guiados. |
| `fig2_ondulatorio_TE.png` | Solución gráfica para modos TE: intersecciones del círculo de radio V con las curvas tan/cot. |
| `fig3_ondulatorio_TM.png` | Solución gráfica para modos TM: igual que TE pero escaladas por (n_co/n_cl)². |
| `fig4_campos_TE.png` | Perfiles transversales normalizados de E_y y H_x para los 3 modos TE. |
| `fig5_campos_TM.png` | Perfiles transversales normalizados de H_y y E_x para los 3 modos TM. |

---

## Estructura del código

```
taller1_codigo_ascii.py
│
├── Parámetros del guía
│   └── n_co, n_cl, h, lambda0, k0, NA, V, R, theta_c
│
├── PARTE 1 — Método de Rayos
│   ├── phi_TE(theta)          Fase de reflexión TE en TIR
│   ├── phi_TM(theta)          Fase de reflexión TM en TIR
│   ├── f_TE_ray(theta, m)     Ecuación de autoconsistencia TE
│   ├── f_TM_ray(theta, m)     Ecuación de autoconsistencia TM
│   └── Búsqueda de raíces con scipy.optimize.brentq en (theta_c, 90°)
│
├── PARTE 2 — Método Ondulatorio
│   ├── ce_TE_even(kappa)      Ecuación característica TE pares
│   ├── ce_TE_odd(kappa)       Ecuación característica TE impares
│   ├── ce_TM_even(kappa)      Ecuación característica TM pares
│   ├── ce_TM_odd(kappa)       Ecuación característica TM impares
│   └── Búsqueda de raíces con scipy.optimize.brentq en (0, R)
│
├── Comparación rayos vs. ondulatorio
│   └── Error relativo en n_eff para cada modo
│
└── Generación de figuras (matplotlib)
    ├── fig1_rayos.png
    ├── fig2_ondulatorio_TE.png
    ├── fig3_ondulatorio_TM.png
    ├── fig4_campos_TE.png
    └── fig5_campos_TM.png
```

---

## Notas sobre los resultados

- Los modos **TE** coinciden exactamente entre ambos métodos (error < 0.001%)
  porque la fase de Fresnel TE es equivalente a la ecuación característica TE.

- Los modos **TM** muestran diferencias de hasta 7.8% porque el alto contraste
  de índices (n_co/n_cl = 1.5) invalida la aproximación de guiado débil en la
  que se basan las fases de Fresnel estándar. Los valores del método ondulatorio
  son los más rigurosos.

- Los perfiles de campo TM presentan una discontinuidad visible de E_x en las
  interfaces del núcleo, consecuencia de la condición de continuidad de ε·E_x
  (no de E_x) en la frontera.

---

## Convención de ángulos

El ángulo θ en este código se mide desde la **normal de la interfaz** (eje x).
El solver web de referencia usa el ángulo desde el **eje z** (dirección de
propagación), que es el complementario: θ_eje_z = 90° − θ_normal.

---

*Taller 1, Fotónica — Universidad Nacional de Colombia, Sede Medellín, 2025*
