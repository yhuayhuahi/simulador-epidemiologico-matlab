# Simulador Epidemiológico Compartimental (SIR / SEIR) en MATLAB

[![MATLAB](https://img.shields.io/badge/MATLAB-R2026a-blue.svg)](https://www.mathworks.com/products/matlab.html)
[![Release](https://img.shields.io/badge/Release-v1.0--release-success.svg)](https://github.com/yhuayhuahi/simulador-epidemiologico-matlab/releases/tag/v1.0-release)
[![Beta Snapshot](https://img.shields.io/badge/Branch-v0.9--beta-orange.svg)](https://github.com/yhuayhuahi/simulador-epidemiologico-matlab/tree/v0.9-beta)
[![QA Tests](https://img.shields.io/badge/QA%20Tests-100%25%20Passed%20(5%2F5)-brightgreen.svg)](tests/)
[![License](https://img.shields.io/badge/License-MIT-lightgrey.svg)](LICENSE)

**Trabajo Final de Laboratorio** — Asignatura: *Métodos Numéricos* (Práctica 11)  
**Institución:** Escuela Profesional de Ingeniería de Sistemas — Universidad Nacional de San Agustín de Arequipa (UNSA)  
**Autor:** Yourdyy Yossimar Huayhua Hillpa (`yhuayhuahi@unsa.edu.pe`)  
**Docente:** Ing. Jesús Heraclio Zúñiga Cueva  

---

## 📌 Descripción General

Simulador computacional y experimental basado en modelos epidemiológicos compartimentales (**SIR y SEIR**), implementado **100% desde cero en MATLAB** sin utilizar librerías numéricas de caja negra (`\`, `linsolve`, `lu`, `inv`, `spline`, `interp1`, `ode45`, `ode23`).

El sistema articula de manera estrictamente secuencial tres pilares del análisis numérico moderno:
1. **Interpolación Numérica:** Reconstrucción de series clínicas incompletas (20% de vacíos inducidos) mediante **Splines Cúbicos Naturales** ($C^2$) frente a la formulación polinómica global de **Lagrange** (demostrando y mitigando el fenómeno de Runge).
2. **Sistemas de Ecuaciones Lineales:** Aproximación de derivadas temporales por diferencias finitas centradas de segundo orden $\mathcal{O}(\Delta t^2)$ y resolución de las ecuaciones normales de mínimos cuadrados lineales (LSQ) mediante **Eliminación Gaussiana con Pivoteo Parcial** y **Factorización $PA = LU$** para calibrar $(\beta, \gamma)$ y el número básico de reproducción $\mathcal{R}_0 = \beta / \gamma$.
3. **Integración Numérica:** Resolvedor vectorial explícito de **Runge-Kutta de 4to Orden (RK4)** con orden asintótico experimental $p = 4.05 \approx 4.00$, error de conservación de masa poblacional $|S+I+R - N| < 10^{-12}$ y barrera de no negatividad física.

---

## 🖥️ Interfaz Gráfica de Usuario (GUI v1.0)

La aplicación interactiva (`src/ui/epidemic_simulator_app.m`) fue desarrollada utilizando los componentes modernos de MATLAB App Building (`uifigure`, `uigridlayout`, `uiaxes`):

![Interfaz Gráfica del Simulador](figures/fig5_gui_simulador.png)

### Características Principales:
- **Carga de Datasets:** Soporte para el brote histórico de Influenza A (H1N1) de 1978 en internado británico ($N = 763$, 14 días), dataset con 20% de vacíos, control sintético y carga personalizada mediante `uigetfile`.
- **Selector de Métodos:** Conmutación dinámica entre Splines Cúbicos Naturales y Lagrange, así como entre Eliminación Gaussiana y Factorización LU.
- **Intervención en Tiempo Real (BUG-01 Resuelto):** Slider interactivo de reducción porcentual de contagio $\beta$ (0% a 80%) y día de inicio $t_{\text{int}}$, recalculando en tiempo real la curva mitigada y el porcentaje de casos evitados en el pico.
- **Exportación Científica (BUG-02 Resuelto):** Exportación de la tabla numérica temporal a CSV y guardado de la gráfica científica a PNG de alta resolución (300 DPI) mediante `uiputfile` y `exportgraphics`.
- **Validación Preventiva (BUG-03 Resuelto):** Control preventivo de límites físicos y despliegue de alertas modales `uialert` ante parámetros inconsistentes ($h \le 0, N \le 0, I_0 \ge N, T \le h$).

---

## 🔬 Evidencias Experimentales y Validación Numérica

| Reconstrucción 20% Vacíos (Spline vs Lagrange) | Calibración SIR / SEIR vs Datos BMJ 1978 |
|:---:|:---:|
| ![Fig 1](figures/fig1_interpolacion_vacios.png) | ![Fig 2](figures/fig2_calibracion_rk4_sir_seir.png) |
| **Convergencia $O(h^4)$ y Conservación** | **Escenarios de Intervención Sanitaria** |
| ![Fig 3](figures/fig3_convergencia_rk4_conservacion.png) | ![Fig 4](figures/fig4_escenarios_intervencion.png) |

---

## 🚀 Inicio Rápido (Quick Start)

Abra MATLAB en la raíz del repositorio y ejecute:

```matlab
% Iniciar la Interfaz Gráfica de Usuario interactiva (v1.0)
main();

% Ejecutar una corrida demostrativa completa por consola (CLI)
main('cli');

% Ejecutar la batería completa de pruebas automatizadas QA
main('test');
```

---

## 🧪 Batería de Pruebas de Aseguramiento de la Calidad (QA)

El proyecto incluye una suite automatizada de pruebas exhaustivas (`tests/run_all_tests.m`):

| Test Suite | Estado | Tiempo | Criterio de Aceptación Verificado |
|:---|:---:|:---:|:---|
| `test_linear_systems.m` | **PASSED** | 0.489 s | Hilbert 4x4 ($\|err\| = 6.11 \times 10^{-13}$), 6x6, 8x8; $n=10, 50$; singularidad Gauss/LU; $PA = LU$ exacto. |
| `test_interpolation.m` | **PASSED** | 0.054 s | Error en nodos $< 10^{-15}$; $c_1 = c_n = 0$; Mitigación de Runge (Spline RMSE 0.0211 vs Lagrange RMSE 0.3678). |
| `test_rk4_convergence.m` | **PASSED** | 0.058 s | Problema Cauchy: orden experimental $p = 4.05 \approx 4.00$; Conservación $|S+I+R-N| < 10^{-12}$. |
| `test_edge_cases.m` | **PASSED** | 0.011 s | Manejo robusto de excepciones ante $h \le 0, t_f \le t_0, y_0 < 0$, $<2$ nodos y matrices singulares. |
| `test_end_to_end.m` | **PASSED** | 3.161 s | Reconstrucción BMJ (días 3, 6, 10); consistencia Gauss/LU; pico 293 ind. en $t = 5.70$ d; control sintético con error $< 7\%$. |

**Resultado Global:** `100% de éxito (5/5 suites pasadas en 3.779 s)`.

---

## 📂 Estructura del Repositorio

```text
simulador-epidemiologico/
├── data/                                  # Datasets CSV
│   ├── influenza_campus_completo.csv      # Brote real BMJ 1978 (14 días, N=763)
│   ├── influenza_campus_faltantes_20pct.csv # Dataset con 20% de vacíos (días 3, 6, 10)
│   └── sir_sintetico_validacion.csv       # Control sintético (beta=1.66, gamma=0.44)
├── figures/                               # Figuras generadas a 300 DPI (IEEE)
│   ├── fig1_interpolacion_vacios.png
│   ├── fig2_calibracion_rk4_sir_seir.png
│   ├── fig3_convergencia_rk4_conservacion.png
│   ├── fig4_escenarios_intervencion.png
│   └── fig5_gui_simulador.png
├── scripts/
│   └── generate_paper_figures.m           # Generador automático de figuras a 300 DPI
├── src/
│   ├── models/
│   │   ├── sir_ode.m                      # EDOs del modelo SIR clásico con intervención
│   │   └── seir_ode.m                     # EDOs del modelo SEIR con periodo de latencia
│   ├── numerics/
│   │   ├── calibrate_sir_lsq.m            # Calibración LSQ por diferencias finitas
│   │   ├── cubic_spline_interp.m          # Splines Cúbicos Naturales C^2
│   │   ├── gauss_elim_pivot.m             # Eliminación Gaussiana con pivoteo parcial
│   │   ├── lagrange_interp.m              # Interpolación polinómica global de Lagrange
│   │   ├── lu_factorization.m             # Factorización PA = LU
│   │   └── rk4_solver.m                   # Resolvedor vectorial RK4 con no-negatividad
│   └── ui/
│       └── epidemic_simulator_app.m       # Interfaz Gráfica interactiva completa (v1.0)
├── tests/
│   ├── qa_results.mat                     # Archivo de resultados numéricos
│   ├── qa_summary.txt                     # Reporte textual de ejecución QA
│   ├── run_all_tests.m                    # Runner principal de pruebas
│   ├── test_edge_cases.m
│   ├── test_end_to_end.m
│   ├── test_interpolation.m
│   ├── test_linear_systems.m
│   └── test_rk4_convergence.m
├── LICENSE                                # Licencia de código abierto MIT
├── main.m                                 # Punto de entrada unificado (gui / cli / test)
└── README.md                              # Documentación del proyecto
```

---

## 🌿 Estrategia de Ramas y Trazabilidad Git

- **Rama `v0.9-beta` (Tag `v0.9-beta-release`):** Snapshot inmutable del Segundo Entregable con el núcleo numérico puro, la batería de pruebas QA y la GUI Beta inicial.
- **Rama `main` (Tag `v1.0-release`):** Versión final del Tercer Entregable conteniendo la GUI v1.0 completa, listeners de interacción en vivo, exportadores de alta resolución y suite de figuras científicas.

---

## 📄 Licencia

Este proyecto se distribuye bajo los términos de la Licencia de Código Abierto MIT. Consulte el archivo [LICENSE](LICENSE) para mayores detalles.
