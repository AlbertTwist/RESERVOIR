"""
Wellbore Multiphase Flow Model

This module implements the governing equations for multiphase flow in
vertical and inclined wellbores. The model includes:
- Mass conservation for each phase
- Mixture momentum conservation
- Energy balance (optional)
- Pressure drop calculations

The model couples with the drift-flux correlation to determine
void fraction and phase velocities.

Author: PyReSim Development Team
Reference: Coupled wellbore/reservoir simulator for liquid loading
"""

import numpy as np
from scipy.integrate import odeint
from scipy.optimize import fsolve

class WellboreFlowModel:
    """
    Multiphase flow model for wellbore calculations.

    Solves coupled equations for pressure, temperature, and
    phase holdups along the wellbore.
    """

    def __init__(self, wellbore_geometry, inclination_profile=None):
        """
        Initialize wellbore flow model.

        Parameters:
        -----------
        wellbore_geometry : dict
            Dictionary containing:
            - 'depth': Total well depth [m]
            - 'diameter': Inner diameter [m]
            - 'roughness': Absolute roughness [m]
        inclination_profile : array, optional
            Inclination angle vs depth [degrees]
            If None, assumes vertical well
        """
        self.depth_total = wellbore_geometry['depth']
        self.D = wellbore_geometry['diameter']
        self.roughness = wellbore_geometry.get('roughness', 4.6e-5)  # Steel pipe

        # Inclination profile
        if inclination_profile is None:
            self.theta = lambda z: 90.0  # Vertical well
        else:
            self.theta = inclination_profile

        self.g = 9.81  # m/s2

    def pressure_gradient_multiphase(self, z, P, qg, ql, fluid_props, drift_flux_model,
                                     flow_pattern):
        """
        Calculate pressure gradient for multiphase flow.

        dP/dz = (dP/dz)_hydrostatic + (dP/dz)_friction + (dP/dz)_acceleration

        Parameters:
        -----------
        z : float
            Depth position [m]
        P : float
            Pressure at depth z [Pa]
        qg : float
            Gas volumetric flow rate [m3/s]
        ql : float
            Liquid volumetric flow rate [m3/s]
        fluid_props : dict
            Fluid properties (functions of P and T)
        drift_flux_model : DriftFluxModel
            Drift-flux model for void fraction
        flow_pattern : str
            Current flow pattern

        Returns:
        --------
        dPdz : float
            Pressure gradient [Pa/m] (positive downward)
        """
        # Cross-sectional area
        A = np.pi * self.D**2 / 4

        # Superficial velocities
        vsg = qg / A
        vsl = ql / A

        # Get fluid properties at current conditions
        rho_g = fluid_props['rho_g'](P)
        rho_l = fluid_props['rho_l'](P)
        mu_g = fluid_props['mu_g'](P)
        mu_l = fluid_props['mu_l'](P)
        sigma = fluid_props['sigma']

        # Update flow pattern in drift-flux model
        drift_flux_model.update_flow_pattern(flow_pattern)

        # Calculate void fraction
        alpha = drift_flux_model.calculate_void_fraction(
            vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma
        )

        # Calculate phase velocities
        vg, vl, _ = drift_flux_model.calculate_phase_velocities(
            vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma
        )

        # Mixture density
        rho_m = alpha * rho_g + (1 - alpha) * rho_l

        # Mixture velocity
        vm = vsg + vsl

        # 1. Hydrostatic pressure gradient
        theta_rad = np.radians(self.theta(z))
        dP_hydro = rho_m * self.g * np.sin(theta_rad)

        # 2. Frictional pressure gradient
        dP_friction = self._friction_gradient(
            vsg, vsl, alpha, rho_g, rho_l, mu_g, mu_l, flow_pattern
        )

        # 3. Acceleration pressure gradient
        # Simplified: neglect for steady-state flow
        dP_accel = 0.0

        # Total pressure gradient
        dPdz = dP_hydro + dP_friction + dP_accel

        return dPdz

    def _friction_gradient(self, vsg, vsl, alpha, rho_g, rho_l, mu_g, mu_l, flow_pattern):
        """
        Calculate frictional pressure gradient.

        Uses different correlations based on flow pattern.
        """
        # Mixture properties
        rho_m = alpha * rho_g + (1 - alpha) * rho_l
        vm = vsg + vsl

        # Calculate mixture viscosity
        if flow_pattern == 'bubble' or flow_pattern == 'slug':
            # Liquid-dominant viscosity
            mu_m = mu_l * (1 - alpha) + mu_g * alpha
        else:
            # Gas-dominant viscosity (annular, churn)
            mu_m = mu_g * alpha + mu_l * (1 - alpha)

        # Reynolds number
        Re_m = rho_m * vm * self.D / mu_m if mu_m > 0 else 1e6

        # Friction factor (Colebrook-White)
        f = self._friction_factor(Re_m, self.roughness / self.D)

        # Frictional pressure gradient
        if vm > 0:
            dP_friction = f * rho_m * vm**2 / (2 * self.D)
        else:
            dP_friction = 0.0

        # Two-phase multiplier (Lockhart-Martinelli approach)
        if flow_pattern in ['slug', 'churn']:
            # Higher friction for slug/churn flow
            phi_squared = 1 + 5.0 * (1 - alpha)
            dP_friction *= phi_squared

        return dP_friction

    def _friction_factor(self, Re, relative_roughness):
        """
        Calculate Darcy friction factor using Colebrook-White equation.

        Parameters:
        -----------
        Re : float
            Reynolds number
        relative_roughness : float
            epsilon/D

        Returns:
        --------
        f : float
            Darcy friction factor
        """
        if Re < 2300:
            # Laminar flow
            f = 64.0 / Re if Re > 0 else 0.064
        else:
            # Turbulent flow - Colebrook-White (approximation by Swamee-Jain)
            if Re > 0:
                log_term = (relative_roughness / 3.7) + (5.74 / Re**0.9)
                f = 0.25 / (np.log10(log_term))**2
            else:
                f = 0.02

        return f

    def temperature_gradient(self, z, T, P, qg, ql, fluid_props):
        """
        Calculate temperature gradient in wellbore.

        dT/dz = geothermal gradient - Joule-Thomson effect - heat transfer

        Parameters:
        -----------
        z : float
            Depth [m]
        T : float
            Temperature [K]
        P : float
            Pressure [Pa]
        qg, ql : float
            Phase flow rates [m3/s]
        fluid_props : dict
            Fluid properties

        Returns:
        --------
        dTdz : float
            Temperature gradient [K/m]
        """
        # Geothermal gradient (typical value)
        geothermal_grad = 0.025  # K/m (25°C per km)

        # Joule-Thomson coefficient (simplified)
        mu_JT = 0.5e-5  # K/Pa for gas

        # Pressure gradient
        dPdz = 5000  # Approximate [Pa/m]

        # Joule-Thomson effect
        dT_JT = mu_JT * dPdz

        # Total temperature gradient
        dTdz = geothermal_grad + dT_JT

        return dTdz

    def solve_wellbore_profile(self, boundary_conditions, fluid_props,
                               drift_flux_model, flow_pattern_func,
                               n_segments=50):
        """
        Solve for pressure and flow profiles along wellbore.

        Parameters:
        -----------
        boundary_conditions : dict
            'P_wellhead': Wellhead pressure [Pa]
            'T_wellhead': Wellhead temperature [K]
            'qg_surface': Gas rate at surface [m3/s]
            'ql_surface': Liquid rate at surface [m3/s]
        fluid_props : dict
            Fluid property functions
        drift_flux_model : DriftFluxModel
            Drift-flux model instance
        flow_pattern_func : function
            Function to determine flow pattern from conditions
        n_segments : int
            Number of depth segments

        Returns:
        --------
        solution : dict
            Arrays of pressure, temperature, void fraction vs depth
        """
        # Depth array (from wellhead to bottom)
        z_array = np.linspace(0, self.depth_total, n_segments)

        # Initialize arrays
        P_array = np.zeros(n_segments)
        T_array = np.zeros(n_segments)
        alpha_array = np.zeros(n_segments)
        pattern_array = []

        # Boundary conditions at wellhead
        P_array[0] = boundary_conditions['P_wellhead']
        T_array[0] = boundary_conditions['T_wellhead']
        qg = boundary_conditions['qg_surface']
        ql = boundary_conditions['ql_surface']

        # March down the wellbore
        for i in range(1, n_segments):
            dz = z_array[i] - z_array[i-1]

            # Determine flow pattern at current conditions
            A = np.pi * self.D**2 / 4
            vsg = qg / A
            vsl = ql / A

            rho_g = fluid_props['rho_g'](P_array[i-1])
            rho_l = fluid_props['rho_l'](P_array[i-1])
            mu_g = fluid_props['mu_g'](P_array[i-1])
            mu_l = fluid_props['mu_l'](P_array[i-1])
            sigma = fluid_props['sigma']

            pattern = flow_pattern_func(vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma)
            pattern_array.append(pattern)

            # Calculate pressure gradient
            dPdz = self.pressure_gradient_multiphase(
                z_array[i-1], P_array[i-1], qg, ql,
                fluid_props, drift_flux_model, pattern
            )

            # Calculate temperature gradient
            dTdz = self.temperature_gradient(
                z_array[i-1], T_array[i-1], P_array[i-1],
                qg, ql, fluid_props
            )

            # Update pressure and temperature
            P_array[i] = P_array[i-1] + dPdz * dz
            T_array[i] = T_array[i-1] + dTdz * dz

            # Calculate void fraction
            rho_g_new = fluid_props['rho_g'](P_array[i])
            rho_l_new = fluid_props['rho_l'](P_array[i])
            mu_g_new = fluid_props['mu_g'](P_array[i])
            mu_l_new = fluid_props['mu_l'](P_array[i])

            drift_flux_model.update_flow_pattern(pattern)
            alpha_array[i] = drift_flux_model.calculate_void_fraction(
                vsg, vsl, rho_g_new, rho_l_new, mu_g_new, mu_l_new, sigma
            )

        # First element pattern
        pattern_array.insert(0, pattern_array[0] if pattern_array else 'slug')

        solution = {
            'depth': z_array,
            'pressure': P_array,
            'temperature': T_array,
            'void_fraction': alpha_array,
            'flow_pattern': np.array(pattern_array)
        }

        return solution

    def calculate_bottomhole_pressure(self, P_wellhead, qg, ql, fluid_props,
                                      drift_flux_model, flow_pattern='slug'):
        """
        Calculate bottomhole flowing pressure.

        Parameters:
        -----------
        P_wellhead : float
            Wellhead pressure [Pa]
        qg, ql : float
            Flow rates [m3/s]
        fluid_props : dict
            Fluid properties
        drift_flux_model : DriftFluxModel
            Drift-flux model
        flow_pattern : str
            Flow pattern (can be array for varying pattern)

        Returns:
        --------
        P_bottomhole : float
            Bottomhole pressure [Pa]
        """
        # Simple integration using trapezoid rule
        n_points = 100
        z_array = np.linspace(0, self.depth_total, n_points)
        dz = z_array[1] - z_array[0]

        P = P_wellhead
        for z in z_array[1:]:
            dPdz = self.pressure_gradient_multiphase(
                z, P, qg, ql, fluid_props, drift_flux_model, flow_pattern
            )
            P += dPdz * dz

        return P

    def calculate_inflow_performance(self, P_reservoir, qg_max, ql_max, n_points=10):
        """
        Generate inflow performance relationship (IPR).

        Simplified Vogel-type IPR for gas well with liquid production.

        Parameters:
        -----------
        P_reservoir : float
            Reservoir pressure [Pa]
        qg_max : float
            Maximum gas rate (AOF) [m3/s]
        ql_max : float
            Maximum liquid rate [m3/s]
        n_points : int
            Number of points in IPR curve

        Returns:
        --------
        ipr : dict
            'P_wf': array of flowing pressures
            'qg': array of gas rates
            'ql': array of liquid rates
        """
        # Bottomhole flowing pressure array
        P_wf = np.linspace(0.1 * P_reservoir, 0.99 * P_reservoir, n_points)

        # Gas IPR (modified Darcy)
        qg = qg_max * (1 - (P_wf / P_reservoir)**2)

        # Liquid IPR (simplified - proportional to gas)
        ql = ql_max * (1 - (P_wf / P_reservoir))

        ipr = {
            'P_wf': P_wf,
            'qg': qg,
            'ql': ql
        }

        return ipr


class WellboreNode:
    """
    Node in wellbore discretization for fully implicit coupling.

    Each node stores local conditions and connects to adjacent nodes
    and reservoir gridblocks.
    """

    def __init__(self, depth, pressure, temperature, alpha_gas):
        """
        Initialize wellbore node.

        Parameters:
        -----------
        depth : float
            Depth of node [m]
        pressure : float
            Pressure at node [Pa]
        temperature : float
            Temperature at node [K]
        alpha_gas : float
            Gas void fraction [-]
        """
        self.z = depth
        self.P = pressure
        self.T = temperature
        self.alpha = alpha_gas

        # Connection to reservoir
        self.reservoir_connection = None

        # Phase saturations and properties
        self.S_g = alpha_gas
        self.S_l = 1 - alpha_gas

    def connect_to_reservoir(self, gridblock_index, productivity_index):
        """
        Connect wellbore node to reservoir gridblock.

        Parameters:
        -----------
        gridblock_index : int
            Index of connected reservoir gridblock
        productivity_index : float
            Wellbore-reservoir connection PI [m3/Pa/s]
        """
        self.reservoir_connection = {
            'gridblock': gridblock_index,
            'PI': productivity_index
        }

    def calculate_influx(self, P_reservoir):
        """
        Calculate influx from reservoir to wellbore.

        Parameters:
        -----------
        P_reservoir : float
            Reservoir pressure in connected gridblock [Pa]

        Returns:
        --------
        q_total : float
            Total volumetric influx [m3/s]
        """
        if self.reservoir_connection is None:
            return 0.0

        PI = self.reservoir_connection['PI']
        drawdown = P_reservoir - self.P

        q_total = PI * drawdown

        return q_total


# Example usage
if __name__ == "__main__":
    print("Wellbore Multiphase Flow Model")
    print("=" * 50)

    # Define wellbore geometry
    geometry = {
        'depth': 2000,  # m
        'diameter': 0.0762,  # 3 inch (m)
        'roughness': 4.6e-5  # m
    }

    # Create wellbore model
    wellbore = WellboreFlowModel(geometry)

    # Define fluid properties (simplified)
    fluid_props = {
        'rho_g': lambda P: 5.0 * (P / 1e6),  # Gas density [kg/m3]
        'rho_l': lambda P: 1000.0,  # Liquid density [kg/m3]
        'mu_g': lambda P: 1.5e-5,  # Gas viscosity [Pa.s]
        'mu_l': lambda P: 1.0e-3,  # Liquid viscosity [Pa.s]
        'sigma': 0.065  # Surface tension [N/m]
    }

    # Boundary conditions
    bc = {
        'P_wellhead': 500e3,  # 500 kPa
        'T_wellhead': 300,  # K
        'qg_surface': 0.05,  # m3/s
        'ql_surface': 0.002  # m3/s
    }

    # Create drift-flux model
    from drift_flux import DriftFluxModel
    dfm = DriftFluxModel(geometry['diameter'], 90, 'slug')

    # Simple flow pattern function
    def simple_pattern(vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma):
        if vsg > 5:
            return 'annular'
        elif vsg > 2:
            return 'churn'
        else:
            return 'slug'

    print("\nCalculating bottomhole pressure...")
    P_bhp = wellbore.calculate_bottomhole_pressure(
        bc['P_wellhead'], bc['qg_surface'], bc['ql_surface'],
        fluid_props, dfm, 'slug'
    )

    print(f"Wellhead pressure: {bc['P_wellhead']/1e3:.1f} kPa")
    print(f"Bottomhole pressure: {P_bhp/1e3:.1f} kPa")
    print(f"Pressure drop: {(P_bhp - bc['P_wellhead'])/1e3:.1f} kPa")
