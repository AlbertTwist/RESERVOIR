"""
Drift-Flux Model for Two-Phase Gas-Liquid Flow in Wells

This module implements the drift-flux model for calculating void fraction,
slip velocity, and phase velocities in two-phase flow. The model is
applicable to vertical and inclined wells.

The drift-flux model is characterized by:
- Distribution parameter (C0)
- Drift velocity (Vd)

Key equations:
    vg = C0 * vm + Vd
    alpha = jg / (C0 * jm + Vd)

where:
    vg = gas velocity
    vm = mixture velocity
    jg = superficial gas velocity
    jm = superficial mixture velocity
    alpha = void fraction

Author: PyReSim Development Team
Reference: Shi et al. (2005), Bhagwat & Ghajar (2014)
"""

import numpy as np

class DriftFluxModel:
    """
    Drift-Flux model for two-phase gas-liquid flow.

    Calculates void fraction, slip velocity, and phase holdups
    for various flow patterns in vertical and inclined pipes.
    """

    def __init__(self, pipe_diameter, inclination_angle=90.0, flow_pattern='slug'):
        """
        Initialize drift-flux model.

        Parameters:
        -----------
        pipe_diameter : float
            Inner diameter of pipe [m]
        inclination_angle : float
            Angle from horizontal [degrees], 90 = vertical
        flow_pattern : str
            Flow pattern: 'bubble', 'slug', 'churn', 'annular'
        """
        self.D = pipe_diameter
        self.theta = np.radians(inclination_angle)
        self.pattern = flow_pattern
        self.g = 9.81  # m/s2

    def calculate_void_fraction(self, vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma):
        """
        Calculate void fraction using drift-flux correlations.

        Parameters:
        -----------
        vsg : float or array
            Superficial gas velocity [m/s]
        vsl : float or array
            Superficial liquid velocity [m/s]
        rho_g : float
            Gas density [kg/m3]
        rho_l : float
            Liquid density [kg/m3]
        mu_g : float
            Gas viscosity [Pa.s]
        mu_l : float
            Liquid viscosity [Pa.s]
        sigma : float
            Surface tension [N/m]

        Returns:
        --------
        alpha : float or array
            Gas void fraction [-]
        """
        # Calculate mixture velocity
        jm = vsg + vsl

        # Get drift-flux parameters
        C0 = self.distribution_parameter(vsg, vsl, rho_g, rho_l, mu_l)
        Vd = self.drift_velocity(rho_g, rho_l, mu_l, sigma)

        # Calculate void fraction
        # alpha = vsg / (C0 * jm + Vd)
        denominator = C0 * jm + Vd

        # Avoid division by zero
        if np.any(denominator <= 0):
            alpha = np.where(denominator > 0, vsg / denominator, 0.0)
        else:
            alpha = vsg / denominator

        # Constrain void fraction to physical limits [0, 1]
        alpha = np.clip(alpha, 0.0, 1.0)

        return alpha

    def distribution_parameter(self, vsg, vsl, rho_g, rho_l, mu_l):
        """
        Calculate distribution parameter C0.

        The distribution parameter accounts for non-uniform velocity
        and void fraction profiles across the pipe cross-section.

        Parameters:
        -----------
        vsg : float
            Superficial gas velocity [m/s]
        vsl : float
            Superficial liquid velocity [m/s]
        rho_g : float
            Gas density [kg/m3]
        rho_l : float
            Liquid density [kg/m3]
        mu_l : float
            Liquid viscosity [Pa.s]

        Returns:
        --------
        C0 : float
            Distribution parameter [-]
        """
        # Calculate Reynolds number
        jm = vsg + vsl
        Re_m = rho_l * jm * self.D / mu_l if mu_l > 0 else 1e6

        # Pattern-dependent correlations
        if self.pattern == 'bubble':
            # Bubble flow: C0 = 1.2 (typical for vertical flow)
            C0 = 1.2

        elif self.pattern == 'slug':
            # Slug flow: Depends on Reynolds number
            # Bhagwat & Ghajar (2014) correlation
            if Re_m < 2000:  # Laminar
                C0 = 1.15
            else:  # Turbulent
                C0 = 1.2 + 0.02 * np.sin(self.theta)

        elif self.pattern == 'churn':
            # Churn flow: Similar to slug but with higher mixing
            C0 = 1.15 - 0.05 * np.sin(self.theta)

        elif self.pattern == 'annular':
            # Annular flow: Gas core dominates
            C0 = 1.05

        else:
            # Default value for unknown patterns
            C0 = 1.2

        return C0

    def drift_velocity(self, rho_g, rho_l, mu_l, sigma):
        """
        Calculate drift velocity Vd.

        The drift velocity represents the relative velocity between
        phases due to buoyancy effects.

        Parameters:
        -----------
        rho_g : float
            Gas density [kg/m3]
        rho_l : float
            Liquid density [kg/m3]
        mu_l : float
            Liquid viscosity [Pa.s]
        sigma : float
            Surface tension [N/m]

        Returns:
        --------
        Vd : float
            Drift velocity [m/s]
        """
        # Density difference
        delta_rho = rho_l - rho_g

        # Pattern-dependent drift velocity
        if self.pattern == 'bubble':
            # Bubble rise velocity (Harmathy correlation)
            Vd = 1.53 * (sigma * self.g * delta_rho / rho_l**2)**0.25

        elif self.pattern == 'slug':
            # Slug rise velocity (Nicklin-Dumitrescu-Taylor)
            Vd = 0.35 * np.sqrt(self.g * self.D * delta_rho / rho_l)

        elif self.pattern == 'churn':
            # Churn flow: Reduced drift velocity due to turbulence
            Vd = 0.2 * np.sqrt(self.g * self.D * delta_rho / rho_l)

        elif self.pattern == 'annular':
            # Annular flow: Minimal slip
            Vd = 0.0

        else:
            # Default correlation
            Vd = 0.35 * np.sqrt(self.g * self.D * delta_rho / rho_l)

        # Account for inclination
        Vd = Vd * np.sin(self.theta)

        return Vd

    def calculate_slip_velocity(self, vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma):
        """
        Calculate slip velocity between gas and liquid phases.

        Parameters:
        -----------
        (same as calculate_void_fraction)

        Returns:
        --------
        v_slip : float
            Slip velocity [m/s] (positive means gas moves faster)
        """
        # Calculate void fraction
        alpha = self.calculate_void_fraction(vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma)

        # Calculate phase velocities
        if alpha > 0 and alpha < 1:
            vg = vsg / alpha  # Actual gas velocity
            vl = vsl / (1 - alpha)  # Actual liquid velocity
            v_slip = vg - vl
        else:
            v_slip = 0.0

        return v_slip

    def calculate_phase_velocities(self, vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma):
        """
        Calculate actual phase velocities from superficial velocities.

        Parameters:
        -----------
        (same as calculate_void_fraction)

        Returns:
        --------
        vg : float
            Actual gas velocity [m/s]
        vl : float
            Actual liquid velocity [m/s]
        alpha : float
            Gas void fraction [-]
        """
        # Calculate void fraction
        alpha = self.calculate_void_fraction(vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma)

        # Calculate phase velocities
        if alpha > 1e-6 and alpha < (1 - 1e-6):
            vg = vsg / alpha
            vl = vsl / (1 - alpha)
        elif alpha <= 1e-6:
            vg = 0.0
            vl = vsl
        else:  # alpha >= (1 - 1e-6)
            vg = vsg
            vl = 0.0

        return vg, vl, alpha

    def calculate_holdup(self, vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma):
        """
        Calculate liquid holdup (1 - alpha).

        Parameters:
        -----------
        (same as calculate_void_fraction)

        Returns:
        --------
        HL : float
            Liquid holdup [-]
        """
        alpha = self.calculate_void_fraction(vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma)
        HL = 1.0 - alpha

        return HL

    def calculate_mixture_density(self, vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma):
        """
        Calculate mixture density based on void fraction.

        Parameters:
        -----------
        (same as calculate_void_fraction)

        Returns:
        --------
        rho_m : float
            Mixture density [kg/m3]
        """
        alpha = self.calculate_void_fraction(vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma)
        rho_m = alpha * rho_g + (1 - alpha) * rho_l

        return rho_m

    def update_flow_pattern(self, new_pattern):
        """
        Update flow pattern for drift-flux calculations.

        Parameters:
        -----------
        new_pattern : str
            New flow pattern: 'bubble', 'slug', 'churn', 'annular'
        """
        self.pattern = new_pattern


class DriftFluxBhagwatGhajar(DriftFluxModel):
    """
    Drift-flux model using Bhagwat & Ghajar (2014) correlation.

    This is a comprehensive correlation that works for all flow patterns
    and pipe orientations.
    """

    def __init__(self, pipe_diameter, inclination_angle=90.0):
        super().__init__(pipe_diameter, inclination_angle, flow_pattern='general')

    def distribution_parameter(self, vsg, vsl, rho_g, rho_l, mu_l):
        """
        Bhagwat & Ghajar correlation for C0.
        """
        jm = vsg + vsl
        Re_m = rho_l * jm * self.D / mu_l if mu_l > 0 else 1e6

        # Eötvös number
        Eo = self.g * (rho_l - rho_g) * self.D**2 / sigma if 'sigma' in dir() else 100

        # Correlation
        if Re_m < 2000:  # Laminar
            C0 = (2.0 - np.sin(self.theta)) / (1.0 + 0.5 * Eo**0.5)
        else:  # Turbulent
            C0 = 1.2 - 0.1 * np.sqrt(rho_g / rho_l)

        return C0

    def drift_velocity(self, rho_g, rho_l, mu_l, sigma):
        """
        Bhagwat & Ghajar correlation for Vd.
        """
        delta_rho = rho_l - rho_g

        # Modified drift velocity
        Vd = 2.9 * (sigma * self.g * delta_rho / rho_l**2)**0.25
        Vd = Vd * np.sin(self.theta)

        return Vd


# Utility functions
def calculate_mixture_properties(alpha, rho_g, rho_l, mu_g, mu_l):
    """
    Calculate mixture properties from void fraction.

    Parameters:
    -----------
    alpha : float
        Gas void fraction [-]
    rho_g, rho_l : float
        Gas and liquid densities [kg/m3]
    mu_g, mu_l : float
        Gas and liquid viscosities [Pa.s]

    Returns:
    --------
    rho_m : float
        Mixture density [kg/m3]
    mu_m : float
        Mixture viscosity [Pa.s]
    """
    # Mixture density
    rho_m = alpha * rho_g + (1 - alpha) * rho_l

    # Mixture viscosity (simple model)
    mu_m = alpha * mu_g + (1 - alpha) * mu_l

    return rho_m, mu_m


# Example usage and testing
if __name__ == "__main__":
    print("Drift-Flux Model for Two-Phase Flow")
    print("=" * 50)

    # Example: Vertical gas well with slug flow
    D = 0.1  # m
    theta = 90  # degrees (vertical)

    # Create drift-flux model
    dfm = DriftFluxModel(D, theta, flow_pattern='slug')

    # Flow conditions
    vsg = 3.0  # m/s
    vsl = 0.2  # m/s
    rho_g = 50.0  # kg/m3
    rho_l = 1000.0  # kg/m3
    mu_g = 1.5e-5  # Pa.s
    mu_l = 1.0e-3  # Pa.s
    sigma = 0.072  # N/m

    # Calculate void fraction
    alpha = dfm.calculate_void_fraction(vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma)

    # Calculate phase velocities
    vg, vl, alpha = dfm.calculate_phase_velocities(vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma)

    # Calculate slip velocity
    v_slip = dfm.calculate_slip_velocity(vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma)

    # Calculate mixture density
    rho_m = dfm.calculate_mixture_density(vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma)

    print(f"\nFlow Conditions:")
    print(f"  Pattern: {dfm.pattern}")
    print(f"  Superficial gas velocity: {vsg} m/s")
    print(f"  Superficial liquid velocity: {vsl} m/s")
    print(f"\nResults:")
    print(f"  Void fraction: {alpha:.4f}")
    print(f"  Actual gas velocity: {vg:.4f} m/s")
    print(f"  Actual liquid velocity: {vl:.4f} m/s")
    print(f"  Slip velocity: {v_slip:.4f} m/s")
    print(f"  Mixture density: {rho_m:.2f} kg/m3")
    print(f"  Liquid holdup: {1-alpha:.4f}")
