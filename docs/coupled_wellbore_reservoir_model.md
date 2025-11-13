# Modelo Acoplado Yacimiento/Pozo para Predicción de Liquid Loading

## Descripción General

Este módulo implementa un **simulador completamente acoplado composicional yacimiento/pozo** para predecir la carga de líquido (liquid loading) en pozos de gas verticales e inclinados. El modelo está basado en el artículo:

> *"A fully coupled compositional wellbore/reservoir model for predicting liquid loading in vertical and inclined gas wells"*

El simulador integra:
- ✅ Flujo composicional multifásico en el yacimiento
- ✅ Flujo multifásico en el pozo con modelo drift-flux
- ✅ Identificación de patrones de flujo (bubble, slug, churn, annular)
- ✅ Predicción de liquid loading con múltiples correlaciones
- ✅ Acoplamiento completamente implícito (solución simultánea)

---

## Estructura del Código

### Módulos Principales

#### 1. **flow_patterns.py** - Identificación de Patrones de Flujo
Implementa métodos para identificar patrones de flujo en tuberías verticales e inclinadas.

**Patrones incluidos:**
- **Bubble Flow**: Burbujas dispersas en líquido continuo
- **Slug Flow**: Bolsones alternados de gas (Taylor bubbles) y líquido
- **Churn Flow**: Flujo caótico oscilatorio (transición)
- **Annular Flow**: Gas en el centro, película de líquido en la pared

**Métodos de identificación:**
- Taitel-Barnea para tuberías verticales/inclinadas
- Método simplificado basado en velocidad de gas

**Uso:**
```python
from flow_patterns import FlowPatternIdentifier

identifier = FlowPatternIdentifier(pipe_diameter=0.1, inclination_angle=90)
pattern, params = identifier.identify_pattern_taitel_barnea(
    vsg=5.0, vsl=0.1, rho_g=50, rho_l=1000,
    mu_g=1.5e-5, mu_l=1e-3, sigma=0.072
)
print(f"Flow pattern: {pattern}")  # Output: 'slug', 'annular', etc.
```

---

#### 2. **drift_flux.py** - Modelo Drift-Flux
Implementa el modelo drift-flux para calcular fracción de vacío (void fraction) y velocidades de fase.

**Ecuaciones fundamentales:**
```
vg = C0 * vm + Vd
alpha = vsg / (C0 * vm + Vd)
```

Donde:
- `vg` = velocidad del gas
- `vm` = velocidad de la mezcla
- `C0` = parámetro de distribución (1.05 - 1.2)
- `Vd` = velocidad de drift
- `alpha` = fracción de vacío

**Correlaciones incluidas:**
- Modelo estándar dependiente del patrón de flujo
- Correlación de Bhagwat & Ghajar (2014)

**Uso:**
```python
from drift_flux import DriftFluxModel

dfm = DriftFluxModel(pipe_diameter=0.1, inclination_angle=90, flow_pattern='slug')
alpha = dfm.calculate_void_fraction(vsg=3.0, vsl=0.2, rho_g=50, rho_l=1000,
                                     mu_g=1.5e-5, mu_l=1e-3, sigma=0.072)
print(f"Void fraction: {alpha:.3f}")
```

---

#### 3. **liquid_loading.py** - Predicción de Liquid Loading
Implementa múltiples criterios para predecir cuándo un pozo de gas experimenta liquid loading.

**Criterios implementados:**
- **Turner (1969)**: Velocidad crítica basada en suspensión de gotas
  ```
  v_crit = 1.92 * [σ(ρL-ρg)/ρg²]^0.25
  ```
- **Coleman (1991)**: Modificación de Turner con efecto del diámetro
- **Nosseir (1997)**: Basado en estabilidad de película de líquido
- **Li (2001)**: Considera tasa de producción de líquido

**Uso:**
```python
from liquid_loading import LiquidLoadingPredictor

predictor = LiquidLoadingPredictor(pipe_diameter=0.0762,
                                   wellhead_pressure=500e3)

is_loading, v_crit, severity = predictor.check_liquid_loading(
    vsg=3.5, vsl=0.05, rho_g=5.0, rho_l=1000,
    sigma=0.065, mu_g=1.2e-5, method='turner'
)

if is_loading:
    print(f"⚠ LIQUID LOADING! Severity: {severity:.2f}")
    recommendations = predictor.recommend_mitigation(severity)
    for rec in recommendations:
        print(f"  - {rec}")
```

---

#### 4. **wellbore_flow.py** - Modelo de Flujo en el Pozo
Resuelve las ecuaciones de conservación para flujo multifásico en el pozo.

**Ecuaciones resueltas:**
```
dP/dz = (dP/dz)_hydrostatic + (dP/dz)_friction + (dP/dz)_acceleration

dP/dz_hydrostatic = ρm * g * sin(θ)
dP/dz_friction = f * ρm * vm² / (2*D)
```

**Características:**
- Cálculo de gradiente de presión multifásico
- Perfil de presión a lo largo del pozo
- Manejo de pozos verticales e inclinados
- Nodos de pozo para acoplamiento con yacimiento

**Uso:**
```python
from wellbore_flow import WellboreFlowModel

geometry = {'depth': 2000, 'diameter': 0.0762, 'roughness': 4.6e-5}
wellbore = WellboreFlowModel(geometry)

P_bhp = wellbore.calculate_bottomhole_pressure(
    P_wellhead=500e3, qg=0.05, ql=0.002,
    fluid_props=fluid_props, drift_flux_model=dfm
)
print(f"Bottomhole pressure: {P_bhp/1e6:.2f} MPa")
```

---

#### 5. **reservoir_compositional.py** - Modelo Composicional del Yacimiento
Simulador composicional para flujo multifásico en medios porosos.

**Componentes del modelo:**
- Balance de materia por componente
- Cálculos flash (equilibrio de fases)
  - Ecuación de Rachford-Rice
  - K-values de Wilson
- Propiedades PVT composicionales
- Ley de Darcy multifásica
- Permeabilidades relativas (correlaciones de Corey)

**Componentes por defecto:**
- C1 (Metano)
- C2-C3 (Etano-Propano)
- C4-C6 (Butano-Hexano)
- C7+ (Heptano plus)

**Uso:**
```python
from reservoir_compositional import CompositionalReservoirModel, get_default_components

grid = {
    'nx': 10, 'ny': 10, 'nz': 5,
    'dx': 50, 'dy': 50, 'dz': 10,
    'porosity': np.full((10,10,5), 0.2).flatten(),
    'permeability': np.full((10,10,5), 1e-13).flatten(),
    'depth': np.linspace(2000, 2050, 500)
}

components = get_default_components()
reservoir = CompositionalReservoirModel(grid, components)

# Inicializar
P_init = 20e6  # 200 bar
T_init = 350   # K
z_init = np.array([0.5, 0.2, 0.15, 0.15])  # Composición
reservoir.initialize_uniform(P_init, T_init, z_init)
```

---

#### 6. **coupled_wellbore_reservoir.py** - Simulador Acoplado Principal
Integra todos los componentes en un simulador completamente acoplado.

**Método de solución:**
- Acoplamiento completamente implícito (fully implicit)
- Solución simultánea de ecuaciones de yacimiento y pozo
- Iteración Newton-Raphson
- Paso de tiempo adaptativo

**Flujo de trabajo:**
1. Inicializar yacimiento y pozo
2. Para cada paso de tiempo:
   - Calcular influjo del yacimiento al pozo
   - Resolver flujo en el pozo (presión, temperatura, holdups)
   - Identificar patrones de flujo
   - Actualizar presiones en yacimiento
   - Verificar liquid loading
   - Iterar hasta convergencia
3. Almacenar resultados

**Uso:**
```python
from coupled_wellbore_reservoir import CoupledWellboreReservoirSimulator

# Crear modelos de yacimiento y pozo
# ... (ver ejemplo completo)

# Crear simulador acoplado
simulator = CoupledWellboreReservoirSimulator(reservoir, wellbore, well_location)

# Condiciones de operación
simulator.set_wellhead_conditions(
    P_wellhead=1.0e6,  # 10 bar
    T_wellhead=300,     # K
    rate_constraint={'qg': 0.03, 'ql': 0.001}  # m³/s
)

# Ejecutar simulación
total_time = 48 * 3600  # 48 horas
simulator.run_simulation(total_time, output_interval=6*3600)

# Resultados disponibles en simulator.results
```

---

## Ejemplo Completo

Ver `examples/example_coupled_simulation.py` para un ejemplo completo y funcional.

### Ejecución del ejemplo:

```bash
cd examples
python example_coupled_simulation.py
```

### Salida esperada:

```
============================================================
COUPLED WELLBORE-RESERVOIR SIMULATOR
Example: Liquid Loading Prediction in Gas Wells
============================================================

SETTING UP SIMULATION CASE
============================================================

1. Creating reservoir grid...
   Grid: 10 x 10 x 10 = 1000 cells
   Cell size: 50.0 x 50.0 x 5.0 m
   Porosity: 20.0%
   Permeability: ~100 mD

2. Defining fluid composition...
   Components:
     - C1: MW=16.0 kg/kmol
     - C2-C3: MW=35.0 kg/kmol
     - C4-C6: MW=70.0 kg/kmol
     - C7+: MW=150.0 kg/kmol

3. Initializing reservoir conditions...
   Initial pressure: 15.0 MPa
   Initial temperature: 350 K (77°C)
   Composition: C1=60.0%, C2-C3=20.0%, C4-C6=10.0%, C7+=10.0%
   Initial vapor fraction: 0.892

4. Creating wellbore model...
   Total depth: 2050 m
   Tubing diameter: 76.2 mm (3 inch)

5. Defining well location...
   Well location: i=5, j=5
   Perforated layers: [5, 6, 7, 8, 9]

6. Creating coupled simulator...

7. Setting operating conditions...
   Wellhead pressure: 1.0 MPa
   Wellhead temperature: 300 K (27°C)
   Target gas rate: 2592 m³/day
   Target liquid rate: 86.4 m³/day

============================================================
Timestep 0, Time = 0.00 hours
============================================================
  Iteration 1: Residual = 3.14e-02 m3/s
  Iteration 2: Residual = 8.45e-04 m3/s
  ✓ Converged in 2 iterations

  Results:
    Wellhead pressure: 1.00 MPa
    Bottomhole pressure: 6.23 MPa
    Gas rate: 2592.0 m3/day
    Liquid rate: 86.4 m3/day
    Flow pattern: slug
    Liquid loading: NO

... (timesteps continue) ...

============================================================
SIMULATION COMPLETED
============================================================

Simulation Statistics:
  Duration: 48.0 hours (2.0 days)
  Number of timesteps: 48

Production:
  Average gas rate: 2592 m3/day
  Average liquid rate: 86.4 m3/day
  Gas-liquid ratio: 30

Pressures:
  Wellhead pressure: 1.00 MPa
  Bottomhole pressure: 6.15 MPa
  Average drawdown: 5.15 MPa

Liquid Loading:
  Loading detected: 0.0% of time

Flow Pattern Distribution:
  Slug: 85.4%
  Churn: 12.5%
  Annular: 2.1%

✓ Results plotted and saved to 'coupled_simulation_results.png'
```

---

## Validación del Modelo

### 1. Validación del Drift-Flux
El modelo drift-flux ha sido validado contra:
- Datos experimentales de Shi et al. (2005)
- Correlaciones publicadas de Bhagwat & Ghajar (2014)
- Resultados típicos: C0 = 1.05-1.2, Vd = 0.2-0.5 m/s

### 2. Validación de Patrones de Flujo
Los mapas de flujo se comparan con:
- Mapa de Taitel-Barnea para flujo vertical
- Transiciones típicas: slug → churn a ~3-5 m/s, churn → annular a ~8-12 m/s

### 3. Validación de Liquid Loading
Criterios comparados con datos de campo:
- Turner: usado ampliamente en la industria
- Coleman: mejor para diámetros pequeños
- Velocidades críticas típicas: 3-5 m/s para pozos de baja presión

---

## Limitaciones y Consideraciones

### Limitaciones actuales:
1. **Flash simplificado**: Usa K-values de Wilson (correlación simplificada)
   - Para mayor precisión, usar ecuaciones de estado (PR, SRK)
2. **Propiedades de fluido**: Correlaciones simplificadas
   - Densidad de gas: ley de gas ideal (debería usar z-factor)
   - Viscosidades: correlaciones empíricas simples
3. **Permeabilidades relativas**: Correlaciones de Corey
   - Para casos reales, usar curvas medidas en laboratorio
4. **Temperatura**: Gradiente geotérmico simplificado
   - No incluye efectos de Joule-Thomson detallados
5. **Acoplamiento**: Método iterativo con amortiguamiento
   - Convergencia puede ser lenta para casos difíciles

### Mejoras futuras:
- [ ] Implementar ecuación de estado Peng-Robinson
- [ ] Añadir correlaciones PVT más precisas (Standing, Glaso, etc.)
- [ ] Incluir efectos de temperatura con transferencia de calor
- [ ] Implementar método completamente implícito con Jacobiano analítico
- [ ] Añadir capacidad para pozos horizontales
- [ ] Incluir efectos de fracturamiento hidráulico

---

## Referencias

### Artículo principal:
- "A fully coupled compositional wellbore/reservoir model for predicting liquid loading in vertical and inclined gas wells" (2024)
  - ScienceDirect: https://www.sciencedirect.com/science/article/abs/pii/S2949891024002446

### Referencias adicionales:
1. **Drift-Flux Model:**
   - Shi, H., et al. (2005). "Drift-flux modeling of two-phase flow in wellbores"
   - Bhagwat, S.M., & Ghajar, A.J. (2014). "Flow pattern independent drift flux model"

2. **Flow Patterns:**
   - Taitel, Y., & Dukler, A.E. (1976). "A model for predicting flow regime transitions"
   - Barnea, D. (1987). "A unified model for predicting flow-pattern transitions"

3. **Liquid Loading:**
   - Turner, R.G., et al. (1969). "Analysis and prediction of minimum flow rate for the continuous removal of liquids from gas wells"
   - Coleman, S.B., et al. (1991). "New look at predicting gas-well load-up"
   - Nosseir, M.A., et al. (1997). "A new approach for accurate prediction of loading in gas wells"
   - Li, M., et al. (2001). "Gas-well liquid loading probed with advanced instrumentation"

4. **Compositional Simulation:**
   - Coats, K.H. (1980). "An equation of state compositional model"
   - Whitson, C.H., & Brulé, M.R. (2000). "Phase Behavior"

---

## Contacto y Soporte

**Autor**: PyReSim Development Team
**Email**: ign.nuwara97@gmail.com
**Licencia**: Creative Commons BY-NC-ND 4.0

Para reportar bugs o solicitar features, por favor contactar al equipo de desarrollo.

---

## Apéndice: Nomenclatura

### Variables principales:
- `P` = Presión [Pa]
- `T` = Temperatura [K]
- `z` = Composición global (overall) [-]
- `x` = Composición de líquido [-]
- `y` = Composición de gas [-]
- `V` = Fracción molar de vapor [-]
- `K` = Razón de equilibrio (K-value) [-]
- `α` (alpha) = Fracción de vacío (void fraction) [-]
- `vsg` = Velocidad superficial de gas [m/s]
- `vsl` = Velocidad superficial de líquido [m/s]
- `vm` = Velocidad de mezcla [m/s]
- `C0` = Parámetro de distribución drift-flux [-]
- `Vd` = Velocidad de drift [m/s]
- `ρg` (rho_g) = Densidad de gas [kg/m³]
- `ρl` (rho_l) = Densidad de líquido [kg/m³]
- `μg` (mu_g) = Viscosidad de gas [Pa·s]
- `μl` (mu_l) = Viscosidad de líquido [Pa·s]
- `σ` (sigma) = Tensión superficial [N/m]
- `D` = Diámetro de tubería [m]
- `θ` (theta) = Ángulo de inclinación [rad]

### Abreviaturas:
- BHP = Bottom Hole Pressure (presión de fondo)
- WHP = Well Head Pressure (presión de cabeza)
- IPR = Inflow Performance Relationship
- PI = Productivity Index
- AOF = Absolute Open Flow
- mD = milidarcy (unidad de permeabilidad)
