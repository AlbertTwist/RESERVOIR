"""
Example: Coupled Wellbore-Reservoir Simulation with Liquid Loading Prediction

This example demonstrates the use of the fully coupled compositional
wellbore/reservoir simulator to predict liquid loading in a vertical
gas well.

Scenario:
- Gas condensate reservoir at 2000-2050m depth
- Vertical well with 3-inch tubing
- Declining reservoir pressure over time
- Monitoring for liquid loading conditions

Author: PyReSim Development Team
"""

import numpy as np
import matplotlib.pyplot as plt
import sys
import os

# Add parent directories to path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'functions'))

from simulators.coupled_wellbore_reservoir import CoupledWellboreReservoirSimulator
from functions.reservoir_compositional import CompositionalReservoirModel, get_default_components
from functions.wellbore_flow import WellboreFlowModel
from functions.flow_patterns import get_pattern_description


def create_simple_case():
    """
    Create a simple test case for the coupled simulator.

    Returns:
    --------
    simulator : CoupledWellboreReservoirSimulator
        Configured simulator instance
    """
    print("\n" + "="*70)
    print("SETTING UP SIMULATION CASE")
    print("="*70)

    # 1. Define reservoir grid
    print("\n1. Creating reservoir grid...")
    nx, ny, nz = 10, 10, 10
    dx, dy, dz = 50.0, 50.0, 5.0  # meters

    grid = {
        'nx': nx, 'ny': ny, 'nz': nz,
        'dx': dx, 'dy': dy, 'dz': dz,
        'porosity': np.full((nx, ny, nz), 0.20).flatten(),
        'permeability': np.full((nx, ny, nz), 1e-13).flatten(),  # ~100 mD
        'depth': np.linspace(2000, 2050, nx*ny*nz)
    }

    print(f"   Grid: {nx} x {ny} x {nz} = {nx*ny*nz} cells")
    print(f"   Cell size: {dx} x {dy} x {dz} m")
    print(f"   Porosity: {0.20:.1%}")
    print(f"   Permeability: ~100 mD")

    # 2. Define fluid composition
    print("\n2. Defining fluid composition...")
    components = get_default_components()

    print("   Components:")
    for comp in components:
        print(f"     - {comp['name']}: MW={comp['MW']:.1f} kg/kmol")

    # Create reservoir model
    reservoir = CompositionalReservoirModel(grid, components)

    # 3. Initialize reservoir
    print("\n3. Initializing reservoir conditions...")
    P_init = 15.0e6  # 150 bar = 15 MPa
    T_init = 350  # K = 77°C
    z_init = np.array([0.60, 0.20, 0.10, 0.10])  # Gas condensate composition

    reservoir.initialize_uniform(P_init, T_init, z_init)

    print(f"   Initial pressure: {P_init/1e6:.1f} MPa")
    print(f"   Initial temperature: {T_init} K ({T_init-273:.0f}°C)")
    print(f"   Composition: C1={z_init[0]:.1%}, C2-C3={z_init[1]:.1%}, " +
          f"C4-C6={z_init[2]:.1%}, C7+={z_init[3]:.1%}")

    # Test flash calculation
    V, K, x, y = reservoir.flash_calculation(P_init, T_init, z_init)
    print(f"   Initial vapor fraction: {V:.3f}")

    # 4. Define wellbore geometry
    print("\n4. Creating wellbore model...")
    wellbore_geom = {
        'depth': 2050,  # meters
        'diameter': 0.0762,  # 3 inch = 76.2 mm
        'roughness': 4.6e-5  # meters (commercial steel)
    }

    wellbore = WellboreFlowModel(wellbore_geom)

    print(f"   Total depth: {wellbore_geom['depth']} m")
    print(f"   Tubing diameter: {wellbore_geom['diameter']*1000:.1f} mm (3 inch)")
    print(f"   Surface roughness: {wellbore_geom['roughness']*1e6:.1f} μm")

    # 5. Define well location and perforations
    print("\n5. Defining well location...")
    # Vertical well in center of grid, perforated in lower 5 layers
    well_center_i = nx // 2
    well_center_j = ny // 2
    perforation_layers = [5, 6, 7, 8, 9]

    # Calculate well index (Peaceman model)
    k_avg = 1e-13  # m2
    r_well = wellbore_geom['diameter'] / 2
    r_eq = 0.2 * np.sqrt(dx**2 + dy**2)  # Peaceman radius
    skin = 0.0

    WI = 2 * np.pi * k_avg * dz / (np.log(r_eq/r_well) + skin)

    well_loc = {
        'i': [well_center_i] * len(perforation_layers),
        'j': [well_center_j] * len(perforation_layers),
        'k': perforation_layers,
        'well_index': [WI] * len(perforation_layers)
    }

    print(f"   Well location: i={well_center_i}, j={well_center_j}")
    print(f"   Perforated layers: {perforation_layers}")
    print(f"   Well index: {WI:.2e} m3/Pa/s")

    # 6. Create coupled simulator
    print("\n6. Creating coupled simulator...")
    simulator = CoupledWellboreReservoirSimulator(reservoir, wellbore, well_loc)

    # 7. Set operating conditions
    print("\n7. Setting operating conditions...")
    P_wellhead = 1.0e6  # 10 bar = 1 MPa
    T_wellhead = 300  # K = 27°C

    # Production rates
    qg_surface = 0.03  # m3/s = 2592 m3/day
    ql_surface = 0.001  # m3/s = 86.4 m3/day

    rate_constraint = {
        'qg': qg_surface,
        'ql': ql_surface
    }

    simulator.set_wellhead_conditions(P_wellhead, T_wellhead, rate_constraint)

    print(f"   Wellhead pressure: {P_wellhead/1e6:.1f} MPa")
    print(f"   Wellhead temperature: {T_wellhead} K ({T_wellhead-273:.0f}°C)")
    print(f"   Target gas rate: {qg_surface*86400:.0f} m3/day")
    print(f"   Target liquid rate: {ql_surface*86400:.1f} m3/day")

    print("\n" + "="*70)
    print("SETUP COMPLETE - Ready to run simulation")
    print("="*70)

    return simulator


def run_simulation_case():
    """
    Run the simulation and analyze results.
    """
    # Create case
    simulator = create_simple_case()

    # Run simulation
    print("\nStarting simulation...")
    total_time = 48 * 3600  # 48 hours
    output_interval = 6 * 3600  # 6 hours

    simulator.run_simulation(total_time, output_interval)

    # Analyze results
    analyze_results(simulator)


def analyze_results(simulator):
    """
    Analyze and plot simulation results.

    Parameters:
    -----------
    simulator : CoupledWellboreReservoirSimulator
        Completed simulation
    """
    print("\n" + "="*70)
    print("ANALYZING RESULTS")
    print("="*70)

    results = simulator.results

    if len(results['time']) == 0:
        print("No results to analyze")
        return

    # Convert to arrays
    time = np.array(results['time'])
    P_wh = np.array(results['wellhead_pressure'])
    P_bhp = np.array(results['bottomhole_pressure'])
    qg = np.array(results['gas_rate'])
    ql = np.array(results['liquid_rate'])
    loading = np.array(results['loading_detected'])

    # Print statistics
    print(f"\nSimulation Statistics:")
    print(f"  Duration: {time[-1]:.1f} hours ({time[-1]/24:.1f} days)")
    print(f"  Number of timesteps: {len(time)}")
    print(f"\nProduction:")
    print(f"  Average gas rate: {np.mean(qg):.0f} m3/day")
    print(f"  Average liquid rate: {np.mean(ql):.1f} m3/day")
    print(f"  Gas-liquid ratio: {np.mean(qg)/np.mean(ql):.0f}")
    print(f"\nPressures:")
    print(f"  Wellhead pressure: {np.mean(P_wh):.2f} MPa")
    print(f"  Bottomhole pressure: {np.mean(P_bhp):.2f} MPa")
    print(f"  Average drawdown: {np.mean(P_bhp - P_wh):.2f} MPa")
    print(f"\nLiquid Loading:")
    loading_pct = 100 * np.sum(loading) / len(loading)
    print(f"  Loading detected: {loading_pct:.1f}% of time")

    if loading_pct > 0:
        print(f"  ⚠ WARNING: Liquid loading detected!")
        print(f"    Recommendations:")
        print(f"    - Consider installing plunger lift")
        print(f"    - Reduce wellhead pressure if possible")
        print(f"    - Monitor for declining production")

    # Flow pattern distribution
    from collections import Counter
    pattern_counts = Counter(results['flow_pattern'])
    print(f"\nFlow Pattern Distribution:")
    for pattern, count in sorted(pattern_counts.items()):
        pct = 100 * count / len(results['flow_pattern'])
        print(f"  {pattern.capitalize()}: {pct:.1f}%")

    # Create plots
    try:
        create_result_plots(results)
        print("\n✓ Results plotted and saved to 'coupled_simulation_results.png'")
    except Exception as e:
        print(f"\n✗ Could not create plots: {e}")


def create_result_plots(results):
    """
    Create visualization of simulation results.
    """
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle('Coupled Wellbore-Reservoir Simulation Results', fontsize=14, fontweight='bold')

    time = np.array(results['time'])

    # Plot 1: Pressures
    ax1 = axes[0, 0]
    ax1.plot(time, results['wellhead_pressure'], 'b-', linewidth=2, label='Wellhead')
    ax1.plot(time, results['bottomhole_pressure'], 'r-', linewidth=2, label='Bottomhole')
    ax1.set_xlabel('Time (hours)')
    ax1.set_ylabel('Pressure (MPa)')
    ax1.set_title('Pressure Profile')
    ax1.legend()
    ax1.grid(True, alpha=0.3)

    # Plot 2: Production rates
    ax2 = axes[0, 1]
    ax2.plot(time, results['gas_rate'], 'g-', linewidth=2, label='Gas')
    ax2.plot(time, results['liquid_rate'], 'b-', linewidth=2, label='Liquid')
    ax2.set_xlabel('Time (hours)')
    ax2.set_ylabel('Rate (m³/day)')
    ax2.set_title('Production Rates')
    ax2.legend()
    ax2.grid(True, alpha=0.3)

    # Plot 3: Flow patterns
    ax3 = axes[1, 0]
    pattern_map = {'bubble': 0, 'slug': 1, 'churn': 2, 'annular': 3}
    pattern_values = [pattern_map.get(p, 1) for p in results['flow_pattern']]
    ax3.scatter(time, pattern_values, c=pattern_values, cmap='viridis', s=50, alpha=0.7)
    ax3.set_xlabel('Time (hours)')
    ax3.set_ylabel('Flow Pattern')
    ax3.set_yticks([0, 1, 2, 3])
    ax3.set_yticklabels(['Bubble', 'Slug', 'Churn', 'Annular'])
    ax3.set_title('Flow Pattern Evolution')
    ax3.grid(True, alpha=0.3)

    # Plot 4: Liquid loading indicator
    ax4 = axes[1, 1]
    loading_indicator = [1 if x else 0 for x in results['loading_detected']]
    ax4.fill_between(time, 0, loading_indicator, color='red', alpha=0.3, label='Loading')
    ax4.plot(time, loading_indicator, 'r-', linewidth=2)
    ax4.set_xlabel('Time (hours)')
    ax4.set_ylabel('Liquid Loading')
    ax4.set_ylim(-0.1, 1.1)
    ax4.set_yticks([0, 1])
    ax4.set_yticklabels(['No', 'Yes'])
    ax4.set_title('Liquid Loading Detection')
    ax4.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig('coupled_simulation_results.png', dpi=300, bbox_inches='tight')
    print("\n✓ Plot saved as 'coupled_simulation_results.png'")


# Main execution
if __name__ == "__main__":
    print("\n" + "="*70)
    print("COUPLED WELLBORE-RESERVOIR SIMULATOR")
    print("Example: Liquid Loading Prediction in Gas Wells")
    print("="*70)

    try:
        run_simulation_case()
        print("\n" + "="*70)
        print("✓ EXAMPLE COMPLETED SUCCESSFULLY")
        print("="*70)

    except Exception as e:
        print(f"\n✗ Error running simulation: {e}")
        import traceback
        traceback.print_exc()
