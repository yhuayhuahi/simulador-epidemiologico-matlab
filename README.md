# Simulador Epidemiológico Compartimental (SIR/SEIR) en MATLAB

Proyecto Final de Laboratorio — **Métodos Numéricos** (EPIS - UNSA).

## Descripción
Simulador computacional basado en modelos epidemiológicos compartimentales (**SIR / SEIR**) implementado íntegramente en **MATLAB R2026a** sin funciones de caja negra para el núcleo numérico. Integra un *pipeline* secuencial de tres métodos numéricos:

1. **Interpolación Numérica:** Splines Cúbicos Naturales e Interpolación de Lagrange para reconstrucción de series clínicas incompletas.
2. **Sistemas de Ecuaciones Lineales:** Mínimos Cuadrados resueltos mediante Eliminación Gaussiana con Pivoteo Parcial y Factorización LU para calibrar $(\beta, \gamma)$ y $\mathcal{R}_0$.
3. **Integración Numérica:** Método de Runge-Kutta de 4to Orden (RK4) para proyectar las curvas $S(t), E(t), I(t), R(t)$ y evaluar escenarios de intervención.

## Estructura del Repositorio
```text
simulador-epidemiologico/
├── data/            # Datasets CSV (BMJ 1978 completo, ~20% vacíos y sintético)
├── docs/            # Documentación técnica del proyecto
├── scripts/         # Scripts auxiliares y generación de figuras
├── src/
│   ├── models/      # Ecuaciones diferenciales SIR y SEIR
│   ├── numerics/    # Algoritmos puros desde cero
│   └── ui/          # Interfaz gráfica nativa (uifigure)
└── tests/           # Pruebas unitarias, convergencia, integración y edge cases
```

## Estado del Proyecto (Fase 1)
- [x] Estructura del repositorio y datasets de validación (`data/`).
- [ ] Núcleo numérico puro, pruebas QA y GUI Beta (`v0.9-beta`).
- [ ] GUI v1.0, figuras científicas y release final (`v1.0-release`).
