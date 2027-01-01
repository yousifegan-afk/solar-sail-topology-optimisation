"""
Solar sail first-order physics: radiation pressure, sail loading, characteristic
acceleration, and a simple mass budget.  Reference: C. R. McInnes, "Solar
Sailing: Technology, Dynamics and Mission Applications" (Springer, 2004), ch. 2.
"""
import numpy as np

SOLAR_CONSTANT = 1361.0          # W/m^2 at 1 AU
C_LIGHT = 299_792_458.0          # m/s
P_1AU = SOLAR_CONSTANT / C_LIGHT # N/m^2 momentum flux at 1 AU (~4.54e-6)
MU_SUN = 1.32712440018e20        # m^3/s^2
AU = 1.495978707e11              # m
G_1AU = MU_SUN / AU**2           # ~5.93e-3 m/s^2, solar gravity at 1 AU
SIGMA_CRIT = 2 * P_1AU / G_1AU   # ~1.53e-3 kg/m^2: loading for which SRP = gravity


def characteristic_acceleration(mass_kg, area_m2, efficiency=0.85):
    """a_c = 2 * eta * P / sigma  [m/s^2], sail facing the Sun at 1 AU.

    efficiency (eta) lumps non-ideal reflectivity, wrinkles and billowing;
    0.85-0.9 is a typical assumption for a flat aluminised film.
    """
    sigma = mass_kg / area_m2
    return 2 * efficiency * P_1AU / sigma


def lightness_number(mass_kg, area_m2, efficiency=0.85):
    """beta = SRP acceleration / local solar gravity (independent of distance)."""
    return characteristic_acceleration(mass_kg, area_m2, efficiency) / G_1AU


def srp_force(area_m2, cone_angle_rad=0.0, r_au=1.0, efficiency=0.85):
    """Force magnitude of an ideal flat sail; cone angle measured from Sun line."""
    return 2 * efficiency * P_1AU * area_m2 * np.cos(cone_angle_rad) ** 2 / r_au**2


def membrane_areal_density(thickness_um=2.5, rho_film=1420.0, coating_um=0.1,
                           rho_coating=2700.0):
    """kg/m^2 of a polyimide-like film with an aluminium reflective coating."""
    return thickness_um * 1e-6 * rho_film + coating_um * 1e-6 * rho_coating


def square_sail_mass(side_m, payload_kg, boom_lin_density_kg_m=0.05,
                     film_kg_m2=None, n_booms=4):
    """Mass of a classic 4-quadrant square sail with diagonal booms.

    Booms run from the hub to each corner: length = side / sqrt(2).
    """
    film = membrane_areal_density() if film_kg_m2 is None else film_kg_m2
    area = side_m**2
    boom_len = n_booms * side_m / np.sqrt(2)
    return {
        "area": area,
        "film": film * area,
        "booms": boom_lin_density_kg_m * boom_len,
        "payload": payload_kg,
        "total": film * area + boom_lin_density_kg_m * boom_len + payload_kg,
    }
