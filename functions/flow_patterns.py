"""
Flow Pattern Identification for Gas-Liquid Two-Phase Flow in Wells

This module implements various flow pattern identification methods for
vertical and inclined gas wells, based on published correlations and
flow regime maps.

Flow patterns included:
- Bubble flow
- Slug flow
- Churn flow
- Annular flow (mist flow)

Author: PyReSim Development Team
Based on: Flow pattern maps from Taitel & Dukler, Barnea, and others
"""

import numpy as np

class FlowPatternIdentifier:
    """
    Identifies flow patterns in gas-liquid two-phase flow in pipes.

    Supports vertical and inclined wells using dimensionless numbers
    and flow regime transition criteria.
    """

    def __init__(self, pipe_diameter, inclination_angle=90.0):
        """
        Initialize flow pattern identifier.

        Parameters:
        -----------
        pipe_diameter : float
            Inner diameter of pipe/wellbore [m]
        inclination_angle : float
            Angle from horizontal [degrees], 90 = vertical, 0 = horizontal
        """
        self.D = pipe_diameter
        self.theta = np.radians(inclination_angle)  # Convert to radians
        self.g = 9.81  # Gravity acceleration [m/s2]

    def identify_pattern_taitel_barnea(self, vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma):
        """
        Identify flow pattern using Taitel-Barnea method for vertical/inclined pipes.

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
        mu_g : float
            Gas viscosity [Pa.s]
        mu_l : float
            Liquid viscosity [Pa.s]
        sigma : float
            Surface tension [N/m]

        Returns:
        --------
        pattern : str
            Flow pattern: 'bubble', 'slug', 'churn', 'annular'
        transition_params : dict
            Dictionary with transition parameters for analysis
        """

        # Calculate mixture velocity
        vm = vsg + vsl

        # Calculate dimensionless numbers
        # Kutateladze number (dimensionless gas velocity)
        K_g = vsg * (rho_g**2 / (self.g * sigma * (rho_l - rho_g)))**0.25

        # Dimensionless liquid velocity
        K_l = vsl * (rho_l**2 / (self.g * sigma * (rho_l - rho_g)))**0.25

        # Calculate transition boundaries
        # Bubble to slug transition (based on void fraction)
        alpha_bubble_slug = 0.25  # Typical void fraction limit for bubble flow

        # Slug to churn transition (Taitel et al.)
        # Based on flooding in falling film
        vsg_slug_churn = 3.1 * (sigma * self.g * (rho_l - rho_g) / rho_g**2)**0.25

        # Churn to annular transition
        # Based on entrainment criterion
        vsg_churn_annular = self._annular_transition_velocity(rho_g, rho_l, sigma)

        # Identify pattern based on transitions
        pattern = self._classify_pattern(vsg, vsl, vsg_slug_churn, vsg_churn_annular,
                                         alpha_bubble_slug, rho_g, rho_l)

        transition_params = {
            'K_g': K_g,
            'K_l': K_l,
            'vsg_slug_churn': vsg_slug_churn,
            'vsg_churn_annular': vsg_churn_annular,
            'alpha_bubble_slug': alpha_bubble_slug
        }

        return pattern, transition_params

    def _annular_transition_velocity(self, rho_g, rho_l, sigma):
        """
        Calculate transition velocity from churn to annular flow.
        Based on Wallis flooding correlation.
        """
        # Wallis parameter
        j_g_star = 0.5 * (1 + np.cos(self.theta))**0.5

        # Transition velocity
        vsg_transition = j_g_star * np.sqrt(self.g * self.D * (rho_l - rho_g) / rho_g)

        return vsg_transition

    def _classify_pattern(self, vsg, vsl, vsg_slug_churn, vsg_churn_annular,
                         alpha_bs, rho_g, rho_l):
        """
        Classify flow pattern based on transition criteria.
        """
        # Estimate void fraction (simple approximation)
        vm = vsg + vsl
        # Using simple slip model for initial estimate
        C0 = 1.2  # Distribution parameter
        vd = 0.35 * np.sqrt(self.g * self.D * (rho_l - rho_g) / rho_l)  # Drift velocity

        if vm > 0:
            alpha = vsg / (C0 * vm + vd)
        else:
            alpha = 0.0

        # Classification logic
        if alpha < alpha_bs and vsl > 0.01:
            return 'bubble'
        elif vsg < vsg_slug_churn:
            return 'slug'
        elif vsg < vsg_churn_annular:
            return 'churn'
        else:
            return 'annular'

    def identify_pattern_simplified(self, vsg, vsl, rho_g, rho_l, sigma):
        """
        Simplified flow pattern identification based on gas velocity.
        Useful for quick estimates.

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
        sigma : float
            Surface tension [N/m]

        Returns:
        --------
        pattern : str
            Flow pattern identification
        """
        # Calculate characteristic velocities
        v_char = np.sqrt(self.g * self.D * (rho_l - rho_g) / rho_g)

        # Dimensionless gas velocity
        vsg_star = vsg / v_char

        # Simple classification
        if vsg_star < 0.3:
            if vsl / (vsg + vsl) > 0.8:
                return 'bubble'
            else:
                return 'slug'
        elif vsg_star < 1.0:
            return 'churn'
        else:
            return 'annular'

    def calculate_flow_regime_number(self, vsg, vsl, rho_g, rho_l, mu_l):
        """
        Calculate dimensionless flow regime numbers.

        Returns:
        --------
        numbers : dict
            Dictionary containing various dimensionless numbers:
            - Froude_gas: Gas Froude number
            - Froude_liquid: Liquid Froude number
            - Reynolds_liquid: Liquid Reynolds number
            - Weber_gas: Gas Weber number
        """
        # Froude numbers
        Fr_g = vsg / np.sqrt(self.g * self.D)
        Fr_l = vsl / np.sqrt(self.g * self.D)

        # Reynolds number for liquid
        Re_l = rho_l * vsl * self.D / mu_l if mu_l > 0 else 0

        # Weber number for gas
        We_g = rho_g * vsg**2 * self.D / sigma if 'sigma' in dir() else 0

        numbers = {
            'Froude_gas': Fr_g,
            'Froude_liquid': Fr_l,
            'Reynolds_liquid': Re_l,
            'Weber_gas': We_g
        }

        return numbers

    def plot_flow_map(self, vsg_range, vsl_range, rho_g, rho_l, mu_g, mu_l, sigma):
        """
        Generate flow pattern map for given fluid properties.

        Parameters:
        -----------
        vsg_range : array
            Range of superficial gas velocities [m/s]
        vsl_range : array
            Range of superficial liquid velocities [m/s]
        (other parameters as in identify_pattern_taitel_barnea)

        Returns:
        --------
        flow_map : 2D array
            Matrix with flow pattern codes:
            0 = bubble, 1 = slug, 2 = churn, 3 = annular
        """
        pattern_map = {'bubble': 0, 'slug': 1, 'churn': 2, 'annular': 3}

        flow_map = np.zeros((len(vsl_range), len(vsg_range)))

        for i, vsl in enumerate(vsl_range):
            for j, vsg in enumerate(vsg_range):
                pattern, _ = self.identify_pattern_taitel_barnea(
                    vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma
                )
                flow_map[i, j] = pattern_map[pattern]

        return flow_map


def get_pattern_description(pattern):
    """
    Get detailed description of flow pattern characteristics.

    Parameters:
    -----------
    pattern : str
        Flow pattern name

    Returns:
    --------
    description : str
        Detailed description of the flow pattern
    """
    descriptions = {
        'bubble': """
        BUBBLE FLOW: Gas phase is dispersed as discrete bubbles in a continuous
        liquid phase. Low gas velocity, high liquid velocity. Most stable pattern.
        Pressure drop is dominated by liquid hydrostatic head.
        """,

        'slug': """
        SLUG FLOW: Alternating pockets of gas (Taylor bubbles) and liquid slugs.
        Intermediate gas velocities. High pressure fluctuations. Common in
        production wells. Can cause mechanical damage due to impact loads.
        """,

        'churn': """
        CHURN FLOW: Chaotic, oscillatory flow. Transition pattern between slug
        and annular. Highly unstable with significant pressure fluctuations.
        Gas and liquid phases are highly mixed. Difficult to predict accurately.
        """,

        'annular': """
        ANNULAR FLOW: Gas flows in the core while liquid flows as a film on the
        pipe wall. High gas velocity, low liquid velocity. Liquid droplets may be
        entrained in gas core (mist flow). Lowest pressure drop per unit length.
        """
    }

    return descriptions.get(pattern, "Unknown flow pattern")


# Example usage and testing
if __name__ == "__main__":
    print("Flow Pattern Identification Module")
    print("=" * 50)

    # Example: Vertical gas well
    D = 0.1  # 100 mm diameter
    theta = 90  # Vertical well

    identifier = FlowPatternIdentifier(D, theta)

    # Example flow conditions
    vsg = 5.0  # m/s
    vsl = 0.1  # m/s
    rho_g = 50.0  # kg/m3
    rho_l = 1000.0  # kg/m3
    mu_g = 1.5e-5  # Pa.s
    mu_l = 1.0e-3  # Pa.s
    sigma = 0.072  # N/m

    pattern, params = identifier.identify_pattern_taitel_barnea(
        vsg, vsl, rho_g, rho_l, mu_g, mu_l, sigma
    )

    print(f"\nFlow Conditions:")
    print(f"  Superficial gas velocity: {vsg} m/s")
    print(f"  Superficial liquid velocity: {vsl} m/s")
    print(f"\nIdentified Pattern: {pattern.upper()}")
    print(f"\nTransition Parameters:")
    for key, value in params.items():
        print(f"  {key}: {value:.4f}")

    print(f"\n{get_pattern_description(pattern)}")
