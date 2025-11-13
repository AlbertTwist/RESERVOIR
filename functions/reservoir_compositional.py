"""
Compositional Reservoir Model

This module implements a compositional reservoir simulator for
multiphase, multicomponent flow in porous media. The model includes:
- Component mass balance equations
- Phase equilibrium (flash calculations)
- Compositional PVT properties
- Darcy's law for multiphase flow

Author: PyReSim Development Team
Reference: Compositional simulation with simplified flash calculations
"""

import numpy as np
from scipy.optimize import fsolve, newton

class CompositionalReservoirModel:
    """
    Compositional reservoir simulator for gas condensate/volatile oil systems.

    Solves component material balance equations coupled with phase
    equilibrium and multiphase flow.
    """

    def __init__(self, grid_properties, fluid_components):
        """
        Initialize compositional reservoir model.

        Parameters:
        -----------
        grid_properties : dict
            'nx', 'ny', 'nz': Grid dimensions
            'dx', 'dy', 'dz': Grid spacing [m]
            'porosity': Porosity array [-]
            'permeability': Permeability array [m2] (can be tensor)
            'depth': Depth of gridblocks [m]
        fluid_components : list of dict
            List of component properties:
            - 'name': Component name
            - 'Pc': Critical pressure [Pa]
            - 'Tc': Critical temperature [K]
            - 'omega': Acentric factor
            - 'MW': Molecular weight [kg/kmol]
        """
        self.nx = grid_properties['nx']
        self.ny = grid_properties['ny']
        self.nz = grid_properties['nz']
        self.n_cells = self.nx * self.ny * self.nz

        self.dx = grid_properties['dx']
        self.dy = grid_properties['dy']
        self.dz = grid_properties['dz']

        self.phi = grid_properties['porosity']  # Array
        self.k = grid_properties['permeability']  # Array
        self.depth = grid_properties['depth']  # Array

        # Fluid components
        self.components = fluid_components
        self.n_components = len(fluid_components)

        # State variables
        self.pressure = None  # Gridblock pressures [Pa]
        self.composition = None  # Overall composition [n_cells x n_components]
        self.saturation_gas = None  # Gas saturation [-]
        self.saturation_liquid = None  # Liquid saturation [-]

        # Constants
        self.g = 9.81  # m/s2
        self.R = 8.314  # J/mol/K

    def initialize_uniform(self, P_initial, T_initial, z_initial):
        """
        Initialize with uniform conditions.

        Parameters:
        -----------
        P_initial : float
            Initial pressure [Pa]
        T_initial : float
            Initial temperature [K]
        z_initial : array
            Initial overall composition [n_components]
        """
        self.pressure = np.full(self.n_cells, P_initial)
        self.temperature = np.full(self.n_cells, T_initial)

        self.composition = np.tile(z_initial, (self.n_cells, 1))

        # Initialize saturations (will be updated by flash)
        self.saturation_gas = np.zeros(self.n_cells)
        self.saturation_liquid = np.ones(self.n_cells)

        # Perform flash to get initial phase splits
        self._flash_all_cells()

    def _flash_all_cells(self):
        """
        Perform flash calculations for all gridblocks.

        Updates gas and liquid saturations based on phase equilibrium.
        """
        for i in range(self.n_cells):
            P = self.pressure[i]
            T = self.temperature[i]
            z = self.composition[i, :]

            # Perform flash calculation
            V, K_values, x, y = self.flash_calculation(P, T, z)

            # Update saturations (simplified - based on molar vapor fraction)
            self.saturation_gas[i] = V
            self.saturation_liquid[i] = 1 - V

    def flash_calculation(self, P, T, z):
        """
        Two-phase flash calculation using Rachford-Rice equation.

        Parameters:
        -----------
        P : float
            Pressure [Pa]
        T : float
            Temperature [K]
        z : array
            Overall composition [n_components]

        Returns:
        --------
        V : float
            Vapor molar fraction [-]
        K : array
            K-values (equilibrium ratios) [-]
        x : array
            Liquid composition [n_components]
        y : array
            Vapor composition [n_components]
        """
        # Calculate K-values using Wilson correlation
        K_values = self.wilson_k_values(P, T)

        # Solve Rachford-Rice equation for vapor fraction
        def rachford_rice(V):
            return np.sum(z * (K_values - 1) / (1 + V * (K_values - 1)))

        # Check if two-phase
        rr_zero = rachford_rice(0.0)
        rr_one = rachford_rice(1.0)

        if rr_zero < 0:
            # Single-phase liquid
            V = 0.0
        elif rr_one > 0:
            # Single-phase vapor
            V = 1.0
        else:
            # Two-phase: solve Rachford-Rice
            V = fsolve(rachford_rice, 0.5)[0]
            V = np.clip(V, 0.0, 1.0)

        # Calculate phase compositions
        x = z / (1 + V * (K_values - 1))  # Liquid
        y = K_values * x  # Vapor

        # Normalize
        x = x / np.sum(x)
        y = y / np.sum(y)

        return V, K_values, x, y

    def wilson_k_values(self, P, T):
        """
        Calculate K-values using Wilson correlation.

        K_i = (Pc_i / P) * exp(5.37 * (1 + omega_i) * (1 - Tc_i / T))

        Parameters:
        -----------
        P : float
            Pressure [Pa]
        T : float
            Temperature [K]

        Returns:
        --------
        K : array
            K-values for each component [-]
        """
        K = np.zeros(self.n_components)

        for i, comp in enumerate(self.components):
            Pc = comp['Pc']
            Tc = comp['Tc']
            omega = comp['omega']

            K[i] = (Pc / P) * np.exp(5.37 * (1 + omega) * (1 - Tc / T))

        return K

    def calculate_phase_densities(self, P, T, x, y):
        """
        Calculate gas and liquid phase densities.

        Uses ideal gas law for gas and simple mixing for liquid.

        Parameters:
        -----------
        P : float
            Pressure [Pa]
        T : float
            Temperature [K]
        x : array
            Liquid composition [n_components]
        y : array
            Vapor composition [n_components]

        Returns:
        --------
        rho_g : float
            Gas density [kg/m3]
        rho_l : float
            Liquid density [kg/m3]
        """
        # Gas density using ideal gas law (real gas EOS would be better)
        MW_g = np.sum([y[i] * self.components[i]['MW'] for i in range(self.n_components)])
        rho_g = P * MW_g / (self.R * T * 1000)  # kg/m3

        # Liquid density (simplified - constant per component)
        rho_l_components = [800, 850, 750, 700, 650][:self.n_components]  # kg/m3
        rho_l = np.sum([x[i] * rho_l_components[i] for i in range(self.n_components)])

        return rho_g, rho_l

    def calculate_phase_viscosities(self, P, T, x, y):
        """
        Calculate gas and liquid phase viscosities.

        Uses simple correlations for each phase.

        Parameters:
        -----------
        P, T : float
            Pressure [Pa], Temperature [K]
        x, y : array
            Phase compositions

        Returns:
        --------
        mu_g : float
            Gas viscosity [Pa.s]
        mu_l : float
            Liquid viscosity [Pa.s]
        """
        # Gas viscosity (simplified)
        mu_g = 1e-5 * (T / 300)**0.7  # Pa.s

        # Liquid viscosity (simplified)
        mu_l = 1e-3 * np.exp(-0.001 * (T - 300))  # Pa.s

        return mu_g, mu_l

    def calculate_transmissibility(self, i, j, direction='x'):
        """
        Calculate transmissibility between gridblocks i and j.

        Parameters:
        -----------
        i, j : int
            Gridblock indices
        direction : str
            Flow direction: 'x', 'y', or 'z'

        Returns:
        --------
        T : float
            Transmissibility [m3]
        """
        # Get permeabilities
        k_i = self.k[i]
        k_j = self.k[j]

        # Harmonic average
        k_avg = 2 * k_i * k_j / (k_i + k_j) if (k_i + k_j) > 0 else 0

        # Cross-sectional area and length
        if direction == 'x':
            A = self.dy * self.dz
            L = self.dx
        elif direction == 'y':
            A = self.dx * self.dz
            L = self.dy
        else:  # z
            A = self.dx * self.dy
            L = self.dz

        # Transmissibility
        T = k_avg * A / L

        return T

    def calculate_phase_potential(self, P_i, P_j, rho, depth_i, depth_j):
        """
        Calculate phase potential difference between blocks.

        Phi = P - rho * g * h

        Parameters:
        -----------
        P_i, P_j : float
            Pressures [Pa]
        rho : float
            Phase density [kg/m3]
        depth_i, depth_j : float
            Depths [m]

        Returns:
        --------
        delta_Phi : float
            Potential difference [Pa]
        """
        Phi_i = P_i - rho * self.g * depth_i
        Phi_j = P_j - rho * self.g * depth_j

        delta_Phi = Phi_j - Phi_i

        return delta_Phi

    def calculate_phase_flux(self, i, j, phase, direction='x'):
        """
        Calculate phase flux between gridblocks using Darcy's law.

        Parameters:
        -----------
        i, j : int
            Gridblock indices
        phase : str
            'gas' or 'liquid'
        direction : str
            Flow direction

        Returns:
        --------
        q_phase : float
            Phase volumetric flux [m3/s]
        """
        # Get transmissibility
        T = self.calculate_transmissibility(i, j, direction)

        # Get phase properties at average conditions
        P_avg = (self.pressure[i] + self.pressure[j]) / 2
        T_avg = (self.temperature[i] + self.temperature[j]) / 2

        # Flash at average conditions
        z_avg = (self.composition[i, :] + self.composition[j, :]) / 2
        V, K, x, y = self.flash_calculation(P_avg, T_avg, z_avg)

        # Get phase density
        rho_g, rho_l = self.calculate_phase_densities(P_avg, T_avg, x, y)
        rho = rho_g if phase == 'gas' else rho_l

        # Get phase viscosity
        mu_g, mu_l = self.calculate_phase_viscosities(P_avg, T_avg, x, y)
        mu = mu_g if phase == 'gas' else mu_l

        # Phase mobility
        S = self.saturation_gas[i] if phase == 'gas' else self.saturation_liquid[i]
        kr = self.relative_permeability(S, phase)
        mobility = kr / mu

        # Potential difference
        delta_Phi = self.calculate_phase_potential(
            self.pressure[i], self.pressure[j], rho,
            self.depth[i], self.depth[j]
        )

        # Darcy flux
        q_phase = T * mobility * delta_Phi

        return q_phase

    def relative_permeability(self, S, phase):
        """
        Calculate relative permeability.

        Uses Corey-type correlations.

        Parameters:
        -----------
        S : float
            Phase saturation [-]
        phase : str
            'gas' or 'liquid'

        Returns:
        --------
        kr : float
            Relative permeability [-]
        """
        # Irreducible saturations
        S_wi = 0.2  # Irreducible water saturation
        S_gr = 0.05  # Residual gas saturation

        if phase == 'gas':
            # Gas relative permeability
            S_star = (S - S_gr) / (1 - S_wi - S_gr)
            S_star = np.clip(S_star, 0, 1)
            kr = S_star**2
        else:
            # Liquid relative permeability
            S_star = (S - S_wi) / (1 - S_wi - S_gr)
            S_star = np.clip(S_star, 0, 1)
            kr = S_star**2

        return kr

    def assemble_jacobian(self):
        """
        Assemble Jacobian matrix for fully implicit solution.

        For each component in each cell, we have:
        d(n_i)/dt = sum(flow_terms) + source_terms

        Returns:
        --------
        J : array
            Jacobian matrix [n_cells*n_components x n_cells*n_components]
        R : array
            Residual vector [n_cells*n_components]
        """
        n_eqs = self.n_cells * self.n_components
        J = np.zeros((n_eqs, n_eqs))
        R = np.zeros(n_eqs)

        # Populate for each cell and component
        # This is simplified - full implementation would be extensive

        return J, R


# Simplified component database
def get_default_components():
    """
    Get default hydrocarbon component properties.

    Returns:
    --------
    components : list
        List of component dictionaries
    """
    components = [
        {
            'name': 'C1',  # Methane
            'Pc': 4.60e6,  # Pa
            'Tc': 190.6,  # K
            'omega': 0.011,
            'MW': 16.04  # kg/kmol
        },
        {
            'name': 'C2-C3',  # Ethane-Propane
            'Pc': 4.25e6,
            'Tc': 320.0,
            'omega': 0.100,
            'MW': 35.0
        },
        {
            'name': 'C4-C6',  # Butane-Hexane
            'Pc': 3.50e6,
            'Tc': 450.0,
            'omega': 0.200,
            'MW': 70.0
        },
        {
            'name': 'C7+',  # Heptane plus
            'Pc': 2.50e6,
            'Tc': 600.0,
            'omega': 0.350,
            'MW': 150.0
        }
    ]

    return components


# Example usage
if __name__ == "__main__":
    print("Compositional Reservoir Model")
    print("=" * 50)

    # Define simple grid
    grid = {
        'nx': 10,
        'ny': 10,
        'nz': 5,
        'dx': 50.0,  # m
        'dy': 50.0,
        'dz': 10.0,
        'porosity': np.full((10, 10, 5), 0.2).flatten(),
        'permeability': np.full((10, 10, 5), 1e-13).flatten(),  # 100 mD
        'depth': np.linspace(2000, 2050, 500)  # m
    }

    # Get components
    components = get_default_components()

    # Create reservoir model
    reservoir = CompositionalReservoirModel(grid, components)

    # Initialize
    P_init = 20e6  # 200 bar
    T_init = 350  # K
    z_init = np.array([0.5, 0.2, 0.15, 0.15])  # Gas condensate composition

    reservoir.initialize_uniform(P_init, T_init, z_init)

    print(f"\nReservoir initialized:")
    print(f"  Grid: {grid['nx']} x {grid['ny']} x {grid['nz']}")
    print(f"  Total cells: {reservoir.n_cells}")
    print(f"  Components: {reservoir.n_components}")
    print(f"  Initial pressure: {P_init/1e6:.1f} MPa")
    print(f"  Initial temperature: {T_init} K")

    # Test flash calculation
    print(f"\nFlash calculation at initial conditions:")
    V, K, x, y = reservoir.flash_calculation(P_init, T_init, z_init)
    print(f"  Vapor fraction: {V:.4f}")
    print(f"  K-values: {K}")
    print(f"  Liquid composition: {x}")
    print(f"  Vapor composition: {y}")

    # Calculate densities
    rho_g, rho_l = reservoir.calculate_phase_densities(P_init, T_init, x, y)
    print(f"\n  Gas density: {rho_g:.2f} kg/m3")
    print(f"  Liquid density: {rho_l:.2f} kg/m3")
