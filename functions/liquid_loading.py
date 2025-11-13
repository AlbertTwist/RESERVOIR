"""
Liquid Loading Prediction for Gas Wells

This module implements various criteria for predicting liquid loading
(liquid accumulation) in gas wells. Liquid loading occurs when the gas
velocity is insufficient to carry liquid droplets to the surface.

Methods included:
- Turner critical velocity
- Coleman critical velocity
- Nosseir minimum velocity
- Li minimum velocity
- Flow reversal detection

Author: PyReSim Development Team
References: Turner (1969), Coleman (1991), Nosseir (1997), Li (2001)
"""

import numpy as np

class LiquidLoadingPredictor:
    """
    Predicts liquid loading conditions in gas wells.

    Liquid loading occurs when gas velocity falls below critical
    velocity needed to lift liquid droplets against gravity.
    """

    def __init__(self, pipe_diameter, wellhead_pressure, wellhead_temp=300):
        """
        Initialize liquid loading predictor.

        Parameters:
        -----------
        pipe_diameter : float
            Inner diameter of tubing [m]
        wellhead_pressure : float
            Wellhead pressure [Pa]
        wellhead_temp : float
            Wellhead temperature [K]
        """
        self.D = pipe_diameter
        self.P_wh = wellhead_pressure
        self.T_wh = wellhead_temp
        self.g = 9.81  # m/s2

    def turner_critical_velocity(self, rho_g, rho_l, sigma, C_turner=1.92):
        """
        Calculate Turner critical gas velocity for liquid loading.

        Turner (1969) criterion based on droplet suspension.

        Parameters:
        -----------
        rho_g : float
            Gas density at wellhead [kg/m3]
        rho_l : float
            Liquid density [kg/m3]
        sigma : float
            Surface tension [N/m]
        C_turner : float
            Turner coefficient (default 1.92 for mist flow)
            Use 1.59 for conservative estimate

        Returns:
        --------
        v_crit : float
            Critical gas velocity [m/s]
        """
        # Turner equation (in SI units)
        # v_crit = C * sqrt(sigma * (rho_l - rho_g) / rho_g^2)^0.25

        v_crit = C_turner * (sigma * (rho_l - rho_g) / rho_g**2)**0.25

        return v_crit

    def coleman_critical_velocity(self, rho_g, rho_l, sigma):
        """
        Calculate Coleman critical velocity for liquid loading.

        Coleman (1991) modified Turner's correlation based on
        field data from wells with various diameters.

        Parameters:
        -----------
        rho_g : float
            Gas density [kg/m3]
        rho_l : float
            Liquid density [kg/m3]
        sigma : float
            Surface tension [N/m]

        Returns:
        --------
        v_crit : float
            Critical gas velocity [m/s]
        """
        # Coleman correlation includes pipe diameter effect
        # Developed for field conditions

        # Calculate Weber number parameter
        We_param = sigma * (rho_l - rho_g) / rho_g**2

        # Coleman equation
        v_crit = 1.59 * We_param**0.25 * (1 + 0.0814 * self.D)

        return v_crit

    def nosseir_minimum_velocity(self, rho_g, rho_l, sigma, mu_g):
        """
        Calculate Nosseir minimum velocity for stable flow.

        Nosseir (1997) correlation based on film flow stability.

        Parameters:
        -----------
        rho_g : float
            Gas density [kg/m3]
        rho_l : float
            Liquid density [kg/m3]
        sigma : float
            Surface tension [N/m]
        mu_g : float
            Gas viscosity [Pa.s]

        Returns:
        --------
        v_min : float
            Minimum gas velocity [m/s]
        """
        # Calculate Reynolds number factor
        Re_factor = rho_g * self.D / mu_g

        # Nosseir correlation
        delta_rho = rho_l - rho_g
        v_min = 5.0 * (sigma * self.g * delta_rho)**(1/3) / rho_g**(1/3)

        return v_min

    def li_minimum_velocity(self, rho_g, rho_l, sigma, vsl):
        """
        Calculate Li minimum gas velocity considering liquid rate.

        Li (2001) correlation accounts for liquid production rate.

        Parameters:
        -----------
        rho_g : float
            Gas density [kg/m3]
        rho_l : float
            Liquid density [kg/m3]
        sigma : float
            Surface tension [N/m]
        vsl : float
            Superficial liquid velocity [m/s]

        Returns:
        --------
        v_min : float
            Minimum gas velocity [m/s]
        """
        # Base critical velocity (similar to Turner)
        v_base = 1.92 * (sigma * (rho_l - rho_g) / rho_g**2)**0.25

        # Correction factor for liquid rate
        # Higher liquid rates require higher gas velocity
        liquid_factor = 1.0 + 0.5 * np.sqrt(vsl)

        v_min = v_base * liquid_factor

        return v_min

    def check_liquid_loading(self, vsg, vsl, rho_g, rho_l, sigma, mu_g=None,
                            method='turner', safety_factor=1.2):
        """
        Check if well is experiencing liquid loading.

        Parameters:
        -----------
        vsg : float
            Actual superficial gas velocity [m/s]
        vsl : float
            Superficial liquid velocity [m/s]
        rho_g : float
            Gas density [kg/m3]
        rho_l : float
            Liquid density [kg/m3]
        sigma : float
            Surface tension [N/m]
        mu_g : float, optional
            Gas viscosity [Pa.s] (required for Nosseir method)
        method : str
            Correlation to use: 'turner', 'coleman', 'nosseir', 'li'
        safety_factor : float
            Safety factor to apply to critical velocity (default 1.2)

        Returns:
        --------
        is_loading : bool
            True if well is experiencing liquid loading
        v_crit : float
            Critical velocity [m/s]
        loading_severity : float
            Ratio of critical to actual velocity (>1 means loading)
        """
        # Calculate critical velocity based on method
        if method == 'turner':
            v_crit = self.turner_critical_velocity(rho_g, rho_l, sigma)

        elif method == 'coleman':
            v_crit = self.coleman_critical_velocity(rho_g, rho_l, sigma)

        elif method == 'nosseir':
            if mu_g is None:
                raise ValueError("mu_g required for Nosseir method")
            v_crit = self.nosseir_minimum_velocity(rho_g, rho_l, sigma, mu_g)

        elif method == 'li':
            v_crit = self.li_minimum_velocity(rho_g, rho_l, sigma, vsl)

        else:
            raise ValueError(f"Unknown method: {method}")

        # Apply safety factor
        v_crit_safe = v_crit * safety_factor

        # Check loading condition
        is_loading = vsg < v_crit_safe

        # Calculate severity
        if vsg > 0:
            loading_severity = v_crit_safe / vsg
        else:
            loading_severity = np.inf

        return is_loading, v_crit_safe, loading_severity

    def predict_loading_time(self, vsg, vsl, wellbore_volume, liquid_holdup):
        """
        Estimate time until severe liquid loading occurs.

        Parameters:
        -----------
        vsg : float
            Superficial gas velocity [m/s]
        vsl : float
            Superficial liquid velocity [m/s]
        wellbore_volume : float
            Total wellbore volume [m3]
        liquid_holdup : float
            Current liquid holdup fraction [-]

        Returns:
        --------
        time_to_loading : float
            Estimated time until loading [hours]
        """
        # Calculate liquid accumulation rate
        A_cross = np.pi * self.D**2 / 4  # Cross-sectional area

        # Liquid influx rate
        Q_liquid_in = vsl * A_cross  # m3/s

        # Estimate liquid removal rate (carried by gas)
        # Simplified: assume some fraction is carried
        carrying_efficiency = min(vsg / 5.0, 1.0)  # 5 m/s reference
        Q_liquid_out = Q_liquid_in * carrying_efficiency

        # Net accumulation rate
        Q_net = Q_liquid_in - Q_liquid_out

        if Q_net <= 0:
            return np.inf  # No loading expected

        # Volume available for accumulation (assuming 60% holdup is critical)
        critical_holdup = 0.6
        volume_available = wellbore_volume * (critical_holdup - liquid_holdup)

        if volume_available <= 0:
            return 0.0  # Already at critical loading

        # Time to reach critical loading
        time_seconds = volume_available / Q_net
        time_hours = time_seconds / 3600.0

        return time_hours

    def dimensionless_velocity(self, vsg, rho_g, rho_l, sigma):
        """
        Calculate dimensionless gas velocity.

        Useful for comparing to universal loading curves.

        Parameters:
        -----------
        vsg : float
            Superficial gas velocity [m/s]
        rho_g : float
            Gas density [kg/m3]
        rho_l : float
            Liquid density [kg/m3]
        sigma : float
            Surface tension [N/m]

        Returns:
        --------
        N_vg : float
            Dimensionless gas velocity (Turner number)
        """
        # Turner dimensionless velocity number
        N_vg = vsg * rho_g**0.5 / (sigma * (rho_l - rho_g))**0.25

        return N_vg

    def recommend_mitigation(self, loading_severity):
        """
        Recommend mitigation strategies based on loading severity.

        Parameters:
        -----------
        loading_severity : float
            Ratio of critical to actual velocity

        Returns:
        --------
        recommendations : list
            List of recommended actions
        """
        recommendations = []

        if loading_severity < 0.8:
            recommendations.append("Well is operating safely above critical velocity")

        elif loading_severity < 1.0:
            recommendations.append("Monitor well - approaching critical conditions")
            recommendations.append("Consider velocity string or compression")

        elif loading_severity < 1.5:
            recommendations.append("LIQUID LOADING DETECTED - Immediate action required")
            recommendations.append("Install plunger lift or gas lift")
            recommendations.append("Reduce wellhead pressure if possible")
            recommendations.append("Consider velocity string (smaller tubing)")

        else:  # Severe loading
            recommendations.append("SEVERE LIQUID LOADING - Well may be dying")
            recommendations.append("Implement artificial lift URGENTLY (plunger, gas lift, ESP)")
            recommendations.append("Consider velocity string installation")
            recommendations.append("Evaluate foaming agents or surfactants")
            recommendations.append("May need compression to lower wellhead pressure")

        return recommendations


class LoadingMonitor:
    """
    Real-time monitoring of liquid loading conditions.

    Tracks trends and provides early warning of loading.
    """

    def __init__(self, predictor):
        """
        Initialize loading monitor.

        Parameters:
        -----------
        predictor : LiquidLoadingPredictor
            Liquid loading predictor instance
        """
        self.predictor = predictor
        self.history = {
            'time': [],
            'vsg': [],
            'loading_severity': [],
            'is_loading': []
        }

    def update(self, time, vsg, vsl, rho_g, rho_l, sigma, mu_g=None):
        """
        Update monitoring with new data point.

        Parameters:
        -----------
        time : float
            Time stamp [hours or days]
        vsg, vsl : float
            Superficial velocities [m/s]
        (other parameters as in check_liquid_loading)

        Returns:
        --------
        status : dict
            Current status and trend information
        """
        # Check current loading status
        is_loading, v_crit, severity = self.predictor.check_liquid_loading(
            vsg, vsl, rho_g, rho_l, sigma, mu_g
        )

        # Store in history
        self.history['time'].append(time)
        self.history['vsg'].append(vsg)
        self.history['loading_severity'].append(severity)
        self.history['is_loading'].append(is_loading)

        # Analyze trend (if enough data points)
        if len(self.history['time']) >= 3:
            recent_severity = self.history['loading_severity'][-3:]
            trend = np.polyfit(range(3), recent_severity, 1)[0]  # Slope
            trend_direction = "worsening" if trend > 0 else "improving"
        else:
            trend = 0
            trend_direction = "insufficient data"

        status = {
            'is_loading': is_loading,
            'severity': severity,
            'critical_velocity': v_crit,
            'actual_velocity': vsg,
            'trend': trend_direction,
            'trend_slope': trend
        }

        return status


# Example usage and testing
if __name__ == "__main__":
    print("Liquid Loading Prediction Module")
    print("=" * 50)

    # Example: Gas well experiencing declining production
    D = 0.0762  # 3 inch tubing (m)
    P_wh = 500e3  # 500 kPa wellhead pressure
    T_wh = 300  # K

    predictor = LiquidLoadingPredictor(D, P_wh, T_wh)

    # Flow conditions
    vsg = 3.5  # m/s - declining
    vsl = 0.05  # m/s - water production
    rho_g = 5.0  # kg/m3 - low pressure gas
    rho_l = 1000.0  # kg/m3
    sigma = 0.065  # N/m
    mu_g = 1.2e-5  # Pa.s

    print(f"\nWell Conditions:")
    print(f"  Tubing diameter: {D*1000:.1f} mm")
    print(f"  Gas velocity: {vsg} m/s")
    print(f"  Liquid velocity: {vsl} m/s")
    print(f"  Gas density: {rho_g} kg/m3")

    # Check loading with different methods
    methods = ['turner', 'coleman', 'li']

    print(f"\n{'Method':<15} {'Critical V':<12} {'Loading?':<10} {'Severity':<10}")
    print("-" * 50)

    for method in methods:
        is_loading, v_crit, severity = predictor.check_liquid_loading(
            vsg, vsl, rho_g, rho_l, sigma, mu_g, method=method
        )

        status = "YES" if is_loading else "NO"
        print(f"{method:<15} {v_crit:<12.2f} {status:<10} {severity:<10.2f}")

    # Get recommendations
    _, _, severity = predictor.check_liquid_loading(
        vsg, vsl, rho_g, rho_l, sigma, mu_g, method='turner'
    )

    print(f"\nRecommendations:")
    recommendations = predictor.recommend_mitigation(severity)
    for i, rec in enumerate(recommendations, 1):
        print(f"{i}. {rec}")
