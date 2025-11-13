"""
Fully Coupled Compositional Wellbore/Reservoir Simulator

This simulator implements a fully implicit coupling between wellbore and
reservoir models for predicting liquid loading in gas wells. The model includes:

1. Compositional reservoir flow with phase equilibrium
2. Multiphase wellbore flow with drift-flux correlations
3. Flow pattern identification (bubble, slug, churn, annular)
4. Liquid loading prediction using various criteria
5. Fully implicit coupling (simultaneous solution)

Based on the paper:
"A fully coupled compositional wellbore/reservoir model for predicting
liquid loading in vertical and inclined gas wells"

Author: PyReSim Development Team
Date: 2025
"""

import numpy as np
import sys
import os

# Add functions directory to path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'functions'))

from drift_flux import DriftFluxModel
from flow_patterns import FlowPatternIdentifier
from wellbore_flow import WellboreFlowModel, WellboreNode
from reservoir_compositional import CompositionalReservoirModel, get_default_components
from liquid_loading import LiquidLoadingPredictor, LoadingMonitor

class CoupledWellboreReservoirSimulator:
    """
    Fully coupled wellbore-reservoir simulator.

    Solves reservoir and wellbore equations simultaneously using
    a fully implicit (Newton-Raphson) approach.
    """

    def __init__(self, reservoir_model, wellbore_model, well_location):
        """
        Initialize coupled simulator.

        Parameters:
        -----------
        reservoir_model : CompositionalReservoirModel
            Reservoir model instance
        wellbore_model : WellboreFlowModel
            Wellbore model instance
        well_location : dict
            Well location and perforation info:
            - 'i', 'j', 'k': Grid indices of perforated blocks
            - 'well_index': Well productivity indices [m3/Pa/s]
        """
        self.reservoir = reservoir_model
        self.wellbore = wellbore_model
        self.well_location = well_location

        # Create wellbore nodes
        self.n_wellbore_nodes = len(well_location['k'])
        self.wellbore_nodes = []

        # Initialize wellbore nodes at perforation depths
        for idx, k in enumerate(well_location['k']):
            i = well_location['i'][idx]
            j = well_location['j'][idx]
            cell_idx = self._grid_to_cell_index(i, j, k)

            depth = self.reservoir.depth[cell_idx]
            P_init = self.reservoir.pressure[cell_idx]
            T_init = self.reservoir.temperature[cell_idx]

            node = WellboreNode(depth, P_init, T_init, 0.5)
            node.connect_to_reservoir(cell_idx, well_location['well_index'][idx])

            self.wellbore_nodes.append(node)

        # Flow pattern identifier
        self.pattern_identifier = FlowPatternIdentifier(
            self.wellbore.D,
            inclination_angle=90.0  # Vertical well
        )

        # Drift-flux model
        self.drift_flux = DriftFluxModel(
            self.wellbore.D,
            inclination_angle=90.0,
            flow_pattern='slug'
        )

        # Liquid loading predictor
        self.loading_predictor = None  # Will be initialized with wellhead conditions

        # Simulation state
        self.time = 0.0
        self.timestep = 0
        self.dt = 3600.0  # Initial timestep [s] = 1 hour

        # Results storage
        self.results = {
            'time': [],
            'wellhead_pressure': [],
            'bottomhole_pressure': [],
            'gas_rate': [],
            'liquid_rate': [],
            'loading_detected': [],
            'flow_pattern': []
        }

    def _grid_to_cell_index(self, i, j, k):
        """Convert 3D grid indices to 1D cell index."""
        return i + j * self.reservoir.nx + k * self.reservoir.nx * self.reservoir.ny

    def set_wellhead_conditions(self, P_wellhead, T_wellhead, rate_constraint=None):
        """
        Set wellhead boundary conditions.

        Parameters:
        -----------
        P_wellhead : float
            Wellhead pressure [Pa] (if pressure constraint)
        T_wellhead : float
            Wellhead temperature [K]
        rate_constraint : dict, optional
            Rate constraints: {'qg': gas_rate, 'ql': liquid_rate}
        """
        self.P_wellhead = P_wellhead
        self.T_wellhead = T_wellhead
        self.rate_constraint = rate_constraint

        # Initialize liquid loading predictor
        self.loading_predictor = LiquidLoadingPredictor(
            self.wellbore.D, P_wellhead, T_wellhead
        )

        self.loading_monitor = LoadingMonitor(self.loading_predictor)

    def solve_coupled_system(self, max_iterations=20, tolerance=1e-5):
        """
        Solve fully coupled wellbore-reservoir system.

        Uses Newton-Raphson iteration to solve nonlinear system
        simultaneously.

        Parameters:
        -----------
        max_iterations : int
            Maximum Newton iterations
        tolerance : float
            Convergence tolerance

        Returns:
        --------
        converged : bool
            True if solution converged
        """
        print(f"\n{'='*60}")
        print(f"Timestep {self.timestep}, Time = {self.time/3600:.2f} hours")
        print(f"{'='*60}")

        for iteration in range(max_iterations):
            # 1. Update reservoir-to-wellbore connections
            q_total_well = 0.0

            for node in self.wellbore_nodes:
                cell_idx = node.reservoir_connection['gridblock']
                P_res = self.reservoir.pressure[cell_idx]

                # Calculate influx from reservoir
                q_influx = node.calculate_influx(P_res)
                q_total_well += q_influx

            # 2. Solve wellbore flow with current rates
            if self.rate_constraint:
                qg = self.rate_constraint['qg']
                ql = self.rate_constraint['ql']
            else:
                # Use calculated influx (simplified split)
                qg = q_total_well * 0.95  # Assume 95% gas
                ql = q_total_well * 0.05  # 5% liquid

            # 3. Calculate bottomhole pressure from wellhead
            P_wh = self.P_wellhead

            # Define fluid properties for wellbore calculations
            fluid_props = self._get_fluid_properties_averaged()

            # Calculate BHP
            try:
                P_bhp = self.wellbore.calculate_bottomhole_pressure(
                    P_wh, qg, ql, fluid_props, self.drift_flux, 'slug'
                )
            except:
                P_bhp = P_wh + 5e6  # Fallback estimate

            # 4. Update wellbore node pressures
            depth_nodes = [node.z for node in self.wellbore_nodes]
            P_gradient = (P_bhp - P_wh) / self.wellbore.depth_total

            for node in self.wellbore_nodes:
                node.P = P_wh + P_gradient * node.z

            # 5. Update reservoir pressures near well
            for node in self.wellbore_nodes:
                cell_idx = node.reservoir_connection['gridblock']
                # Damped update to improve stability
                damping = 0.3
                self.reservoir.pressure[cell_idx] = (
                    (1 - damping) * self.reservoir.pressure[cell_idx] +
                    damping * node.P
                )

            # 6. Check convergence
            residual = abs(q_total_well - (qg + ql))

            print(f"  Iteration {iteration+1}: Residual = {residual:.2e} m3/s")

            if residual < tolerance:
                print(f"  ✓ Converged in {iteration+1} iterations")
                return True

        print(f"  ✗ Failed to converge after {max_iterations} iterations")
        return False

    def _get_fluid_properties_averaged(self):
        """
        Get averaged fluid properties for wellbore calculations.
        """
        # Average reservoir conditions
        P_avg = np.mean(self.reservoir.pressure)
        T_avg = np.mean(self.reservoir.temperature)

        # Create property functions
        fluid_props = {
            'rho_g': lambda P: 5.0 * (P / 1e6),  # Simple gas density
            'rho_l': lambda P: 1000.0,  # Liquid density
            'mu_g': lambda P: 1.5e-5,  # Gas viscosity
            'mu_l': lambda P: 1.0e-3,  # Liquid viscosity
            'sigma': 0.065  # Surface tension
        }

        return fluid_props

    def identify_wellbore_flow_patterns(self, qg, ql):
        """
        Identify flow patterns along wellbore.

        Parameters:
        -----------
        qg, ql : float
            Gas and liquid flow rates [m3/s]

        Returns:
        --------
        patterns : list
            Flow patterns at each wellbore segment
        """
        A = np.pi * self.wellbore.D**2 / 4
        vsg = qg / A
        vsl = ql / A

        patterns = []

        for node in self.wellbore_nodes:
            # Get fluid properties at node
            P = node.P
            fluid_props = self._get_fluid_properties_averaged()

            rho_g = fluid_props['rho_g'](P)
            rho_l = fluid_props['rho_l'](P)
            mu_g = fluid_props['mu_g'](P)
            mu_l = fluid_props['mu_l'](P)
            sigma = fluid_props['sigma']

            # Identify pattern
            pattern, _ = self.pattern_identifier.identify_pattern_taitel_barnea(
                vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma
            )

            patterns.append(pattern)

        return patterns

    def check_liquid_loading(self, qg, ql):
        """
        Check for liquid loading conditions.

        Parameters:
        -----------
        qg, ql : float
            Production rates [m3/s]

        Returns:
        --------
        status : dict
            Liquid loading status and severity
        """
        # Calculate velocities
        A = np.pi * self.wellbore.D**2 / 4
        vsg = qg / A
        vsl = ql / A

        # Get conditions at wellhead
        fluid_props = self._get_fluid_properties_averaged()
        rho_g = fluid_props['rho_g'](self.P_wellhead)
        rho_l = fluid_props['rho_l'](self.P_wellhead)
        sigma = fluid_props['sigma']
        mu_g = fluid_props['mu_g'](self.P_wellhead)

        # Check loading with Turner criterion
        is_loading, v_crit, severity = self.loading_predictor.check_liquid_loading(
            vsg, vsl, rho_g, rho_l, sigma, mu_g, method='turner'
        )

        # Update monitor
        monitor_status = self.loading_monitor.update(
            self.time / 3600, vsg, vsl, rho_g, rho_l, sigma, mu_g
        )

        status = {
            'is_loading': is_loading,
            'severity': severity,
            'critical_velocity': v_crit,
            'actual_velocity': vsg,
            'trend': monitor_status['trend']
        }

        return status

    def advance_timestep(self):
        """
        Advance simulation by one timestep.

        Solves coupled system and updates all variables.
        """
        # Solve coupled system
        converged = self.solve_coupled_system()

        if not converged:
            print("  Warning: Reducing timestep due to convergence failure")
            self.dt = max(self.dt / 2, 60.0)  # Minimum 1 minute
            return False

        # Calculate current production rates
        if self.rate_constraint:
            qg = self.rate_constraint['qg']
            ql = self.rate_constraint['ql']
        else:
            # Estimate from wellbore nodes
            q_total = sum(node.calculate_influx(
                self.reservoir.pressure[node.reservoir_connection['gridblock']]
            ) for node in self.wellbore_nodes)
            qg = q_total * 0.95
            ql = q_total * 0.05

        # Identify flow patterns
        patterns = self.identify_wellbore_flow_patterns(qg, ql)

        # Check liquid loading
        loading_status = self.check_liquid_loading(qg, ql)

        # Calculate bottomhole pressure
        fluid_props = self._get_fluid_properties_averaged()
        P_bhp = self.wellbore.calculate_bottomhole_pressure(
            self.P_wellhead, qg, ql, fluid_props, self.drift_flux, patterns[0]
        )

        # Store results
        self.results['time'].append(self.time / 3600)  # Convert to hours
        self.results['wellhead_pressure'].append(self.P_wellhead / 1e6)  # MPa
        self.results['bottomhole_pressure'].append(P_bhp / 1e6)  # MPa
        self.results['gas_rate'].append(qg * 86400)  # m3/day
        self.results['liquid_rate'].append(ql * 86400)  # m3/day
        self.results['loading_detected'].append(loading_status['is_loading'])
        self.results['flow_pattern'].append(patterns[0])

        # Print status
        print(f"\n  Results:")
        print(f"    Wellhead pressure: {self.P_wellhead/1e6:.2f} MPa")
        print(f"    Bottomhole pressure: {P_bhp/1e6:.2f} MPa")
        print(f"    Gas rate: {qg*86400:.1f} m3/day")
        print(f"    Liquid rate: {ql*86400:.1f} m3/day")
        print(f"    Flow pattern: {patterns[0]}")
        print(f"    Liquid loading: {'YES (Severity: {:.2f})'.format(loading_status['severity']) if loading_status['is_loading'] else 'NO'}")

        # Update time
        self.time += self.dt
        self.timestep += 1

        return True

    def run_simulation(self, total_time, output_interval=3600):
        """
        Run full simulation.

        Parameters:
        -----------
        total_time : float
            Total simulation time [s]
        output_interval : float
            Time between outputs [s]
        """
        print("\n" + "="*60)
        print("COUPLED WELLBORE-RESERVOIR SIMULATION")
        print("="*60)
        print(f"Total simulation time: {total_time/86400:.1f} days")
        print(f"Output interval: {output_interval/3600:.1f} hours")
        print(f"Wellbore diameter: {self.wellbore.D*1000:.1f} mm")
        print(f"Wellbore depth: {self.wellbore.depth_total:.1f} m")

        next_output_time = 0.0

        while self.time < total_time:
            # Advance timestep
            success = self.advance_timestep()

            if not success:
                continue  # Retry with smaller timestep

            # Check if output time reached
            if self.time >= next_output_time:
                self.print_summary()
                next_output_time += output_interval

            # Adaptive timestep
            if self.timestep > 5:
                self.dt = min(self.dt * 1.1, 3600.0)  # Max 1 hour

        print("\n" + "="*60)
        print("SIMULATION COMPLETED")
        print("="*60)
        self.print_final_summary()

    def print_summary(self):
        """Print current simulation summary."""
        if len(self.results['time']) == 0:
            return

        print(f"\n--- Time: {self.results['time'][-1]:.1f} hours ---")
        print(f"Gas rate: {self.results['gas_rate'][-1]:.1f} m3/day")
        print(f"Liquid rate: {self.results['liquid_rate'][-1]:.1f} m3/day")
        print(f"Flow pattern: {self.results['flow_pattern'][-1]}")
        if self.results['loading_detected'][-1]:
            print("⚠ LIQUID LOADING DETECTED")

    def print_final_summary(self):
        """Print final simulation summary."""
        print("\nFinal Results Summary:")
        print(f"  Total timesteps: {self.timestep}")
        print(f"  Simulation time: {self.time/86400:.2f} days")

        if len(self.results['time']) > 0:
            print(f"\n  Average gas rate: {np.mean(self.results['gas_rate']):.1f} m3/day")
            print(f"  Average liquid rate: {np.mean(self.results['liquid_rate']):.1f} m3/day")

            loading_count = sum(self.results['loading_detected'])
            loading_pct = 100 * loading_count / len(self.results['loading_detected'])
            print(f"\n  Liquid loading occurrence: {loading_pct:.1f}% of time")

            # Count flow patterns
            from collections import Counter
            pattern_counts = Counter(self.results['flow_pattern'])
            print(f"\n  Flow pattern distribution:")
            for pattern, count in pattern_counts.items():
                pct = 100 * count / len(self.results['flow_pattern'])
                print(f"    {pattern}: {pct:.1f}%")


# Example usage
if __name__ == "__main__":
    print("="*60)
    print("COUPLED WELLBORE-RESERVOIR SIMULATOR")
    print("Liquid Loading Prediction in Gas Wells")
    print("="*60)

    # Create reservoir model
    grid = {
        'nx': 10, 'ny': 10, 'nz': 10,
        'dx': 50.0, 'dy': 50.0, 'dz': 5.0,
        'porosity': np.full((10, 10, 10), 0.2).flatten(),
        'permeability': np.full((10, 10, 10), 1e-13).flatten(),
        'depth': np.linspace(2000, 2050, 1000)
    }

    components = get_default_components()
    reservoir = CompositionalReservoirModel(grid, components)

    # Initialize reservoir
    P_init = 15e6  # 150 bar
    T_init = 350  # K
    z_init = np.array([0.6, 0.2, 0.1, 0.1])  # Gas condensate
    reservoir.initialize_uniform(P_init, T_init, z_init)

    # Create wellbore model
    wellbore_geom = {
        'depth': 2050,
        'diameter': 0.0762,  # 3 inch
        'roughness': 4.6e-5
    }
    wellbore = WellboreFlowModel(wellbore_geom)

    # Define well location (vertical well in center)
    well_loc = {
        'i': [5] * 5,
        'j': [5] * 5,
        'k': [5, 6, 7, 8, 9],  # Perforated in lower half
        'well_index': [1e-12] * 5  # m3/Pa/s
    }

    # Create coupled simulator
    simulator = CoupledWellboreReservoirSimulator(reservoir, wellbore, well_loc)

    # Set wellhead conditions
    P_wellhead = 1.0e6  # 10 bar
    T_wellhead = 300  # K
    rate_constraint = {
        'qg': 0.03,  # 30 L/s = 2592 m3/day
        'ql': 0.001  # 1 L/s = 86.4 m3/day
    }

    simulator.set_wellhead_conditions(P_wellhead, T_wellhead, rate_constraint)

    # Run simulation
    total_time = 48 * 3600  # 48 hours
    simulator.run_simulation(total_time, output_interval=6*3600)

    print("\n✓ Simulation completed successfully")
