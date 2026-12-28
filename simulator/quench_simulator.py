"""Quenching simulator for a steel bar.

Heat equation along the radius of the bar (finite volumes, explicit time scheme).
Output: core hardness (HV), derived from the time t8/5 the core takes to cool from 800 to 500 °C.
"""
import time
import numpy as np

# The four inputs and their domain (physical units)
NAMES = ["D", "h", "T_aus", "T_bath"]
X_MIN = np.array([10.0, 1000.0, 830.0, 20.0])
X_MAX = np.array([50.0, 8000.0, 900.0, 80.0])

# Steel properties
LAMBDA = 30.0                    # thermal conductivity (W/(m.K))
RHO = 7850.0                     # density (kg/m³)
CP = 600.0                       # specific heat capacity (J/(kg.K))
ALPHA = LAMBDA / (RHO * CP)      # thermal diffusivity (m²/s)

# Film boiling: above this surface temperature, a vapour blanket insulates the bar
T_LEIDENFROST = 550.0

# Parameters of the hardness law
HV_MIN = 250.0                   # hardness of a core cooled very slowly
HV_MAX = 650.0                   # hardness of a fully martensitic core
T50 = 25.5                       # t8/5 (s) at which the hardness is halfway
SLOPE = 2.5                      # steepness of the transition


def h_vapour(T_bath, h):
    """Heat transfer coefficient during film boiling: low, all the more so as the bath is hot and poorly agitated."""
    return (950.0 - 8.0 * T_bath) * (h / 4500.0) ** 0.25


def hardness(t85):
    """Simplified hardenability law: the shorter t8/5, the harder the core."""
    return HV_MIN + (HV_MAX - HV_MIN) / (1.0 + (t85 / T50) ** SLOPE)


def simulate(D, h, T_aus, T_bath, n_cells=150, history=False, t_max=2000.0):
    """Quenching of a bar of diameter D (mm), austenitised at T_aus (°C), plunged into a bath at T_bath (°C)
    with heat transfer coefficient h (W/(m².K)).

    Returns the core hardness (HV).
    With history=True, also returns a dictionary info: t85 (s), runtime_s (computing time),
    iterations (number of time steps), and the curves t, T_surface, T_core.
    """
    start = time.perf_counter()

    # 1. Mesh of the radius: n_cells rings of thickness dr
    R = D / 2000.0                                          # radius in m (D is given in mm)
    dr = R / n_cells                                        # thickness of a ring
    r_faces = np.arange(n_cells + 1) * dr                   # radii of the faces: 0, dr, 2 dr, ..., R
    volume = 0.5 * (r_faces[1:] ** 2 - r_faces[:-1] ** 2)   # volume of each ring (per radian and per metre of length)
    area_over_dr = r_faces[1:-1] / dr                       # area between two neighbouring rings, divided by dr

    # 2. Time step: the explicit scheme is only stable if dt < 0.5 dr² / alpha
    dt = 0.45 * dr ** 2 / ALPHA

    # 3. Initial state: the whole bar at T_aus. T[0] is the core, T[-1] the surface.
    T = np.full(n_cells, float(T_aus))
    h_film = h_vapour(T_bath, h)
    t = 0.0
    iterations = 0
    t800 = None                                             # time at which the core drops below 800 °C
    t500 = None                                             # time at which the core drops below 500 °C
    curve_t = [0.0]
    curve_surface = [T_aus]
    curve_core = [T_aus]
    curve_step = max(1, int(0.05 / dt))                     # one curve point roughly every 0.05 s
    flux = np.zeros(n_cells + 1)                            # heat flux through each face; flux[0] = 0 at the centre (symmetry)

    # 4. Time loop
    while t < t_max:
        # Flux between neighbouring rings (Fourier's law)
        flux[1:-1] = ALPHA * area_over_dr * (T[1:] - T[:-1])

        # Flux at the surface: exchange with the bath, low while the surface is above 550 °C
        T_surface = T[-1]
        if T_surface > T_LEIDENFROST:
            h_surface = h_film
        else:
            h_surface = h
        flux[-1] = -h_surface / (RHO * CP) * R * (T_surface - T_bath)

        # Balance of each ring: what comes in minus what goes out
        T_core_before = T[0]
        T = T + dt * (flux[1:] - flux[:-1]) / volume
        t = t + dt
        iterations = iterations + 1
        T_core = T[0]

        # Core drops below 800 °C: time interpolated within the time step
        if t800 is None and T_core_before >= 800.0 and T_core < 800.0:
            t800 = t - dt * (800.0 - T_core) / (T_core_before - T_core)

        # Keep a few points to plot the cooling curves
        if history and iterations % curve_step == 0:
            curve_t.append(t)
            curve_surface.append(T[-1])
            curve_core.append(T_core)

        # Core drops below 500 °C: the computation is over
        if T_core < 500.0:
            t500 = t - dt * (500.0 - T_core) / (T_core_before - T_core)
            break

    # 5. Core hardness
    t85 = t500 - t800
    HV = hardness(t85)
    if not history:
        return HV

    info = {"t85": t85,
            "runtime_s": time.perf_counter() - start,
            "iterations": iterations,
            "t": np.array(curve_t),
            "T_surface": np.array(curve_surface),
            "T_core": np.array(curve_core)}
    return HV, info
