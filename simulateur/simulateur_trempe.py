"""Simulateur de trempe d'un rond en acier.

Équation de la chaleur sur le rayon de la pièce (volumes finis, schéma explicite en temps).
Sortie : dureté à cœur (HV), déduite du temps t8/5 que met le cœur pour passer de 800 à 500 °C.
"""
import time
import numpy as np

# Les quatre entrées et leur domaine (unités physiques)
NOMS = ["D", "h", "T_aus", "T_bain"]
X_MIN = np.array([10.0, 1000.0, 830.0, 20.0])
X_MAX = np.array([50.0, 8000.0, 900.0, 80.0])

# Propriétés de l'acier
LAMBDA = 30.0                    # conductivité thermique (W/(m.K))
RHO = 7850.0                     # masse volumique (kg/m³)
CP = 600.0                       # capacité thermique massique (J/(kg.K))
ALPHA = LAMBDA / (RHO * CP)      # diffusivité thermique (m²/s)

# Caléfaction : au-dessus de cette température de surface, une couche de vapeur isole la pièce
T_LEIDENFROST = 550.0

# Paramètres de la loi de dureté
HV_MIN = 250.0                   # dureté d'un cœur refroidi très lentement
HV_MAX = 650.0                   # dureté d'un cœur entièrement martensitique
T50 = 25.5                       # t8/5 (s) pour lequel la dureté est à mi-chemin
PENTE = 2.5                      # raideur de la transition


def h_vapeur(T_bain, h):
    """Coefficient d'échange pendant la caléfaction : faible, d'autant plus que le bain est chaud et peu agité."""
    return (950.0 - 8.0 * T_bain) * (h / 4500.0) ** 0.25


def durete(t85):
    """Loi de trempabilité simplifiée : plus t8/5 est court, plus le cœur est dur."""
    return HV_MIN + (HV_MAX - HV_MIN) / (1.0 + (t85 / T50) ** PENTE)


def simule(D, h, T_aus, T_bain, n_mailles=150, profils=False, t_max=2000.0):
    """Trempe d'un rond de diamètre D (mm), austénitisé à T_aus (°C), plongé dans un bain à T_bain (°C)
    de coefficient d'échange h (W/(m².K)).

    Renvoie la dureté à cœur (HV).
    Avec profils=True, renvoie aussi un dictionnaire info : t85 (s), duree_s (durée du calcul),
    iterations (nombre de pas de temps), et les courbes t, T_surface, T_coeur.
    """
    debut = time.perf_counter()

    # 1. Maillage du rayon en n_mailles anneaux d'épaisseur dr
    R = D / 2000.0                                          # rayon en m (D est donné en mm)
    dr = R / n_mailles                                      # épaisseur d'un anneau
    r_faces = np.arange(n_mailles + 1) * dr                 # rayons des faces : 0, dr, 2 dr, ..., R
    volume = 0.5 * (r_faces[1:] ** 2 - r_faces[:-1] ** 2)   # volume de chaque anneau (par radian et par mètre de longueur)
    surface_sur_dr = r_faces[1:-1] / dr                     # surface entre deux anneaux voisins, divisée par dr

    # 2. Pas de temps : le schéma explicite n'est stable que si dt < 0,5 dr² / alpha
    dt = 0.45 * dr ** 2 / ALPHA

    # 3. État initial : toute la pièce à T_aus. T[0] est le cœur, T[-1] la surface.
    T = np.full(n_mailles, float(T_aus))
    h_calefaction = h_vapeur(T_bain, h)
    t = 0.0
    iterations = 0
    t800 = None                                             # instant où le cœur passe sous 800 °C
    t500 = None                                             # instant où le cœur passe sous 500 °C
    courbe_t = [0.0]
    courbe_surface = [T_aus]
    courbe_coeur = [T_aus]
    pas_courbe = max(1, int(0.05 / dt))                     # un point de courbe toutes les 0,05 s environ
    flux = np.zeros(n_mailles + 1)                          # flux à travers chaque face ; flux[0] = 0 au centre (symétrie)

    # 4. Boucle en temps
    while t < t_max:
        # Flux entre anneaux voisins (loi de Fourier)
        flux[1:-1] = ALPHA * surface_sur_dr * (T[1:] - T[:-1])

        # Flux à la surface : échange avec le bain, faible tant que la surface dépasse 550 °C
        T_surface = T[-1]
        if T_surface > T_LEIDENFROST:
            h_surface = h_calefaction
        else:
            h_surface = h
        flux[-1] = -h_surface / (RHO * CP) * R * (T_surface - T_bain)

        # Bilan de chaque anneau : ce qui entre moins ce qui sort
        T_coeur_avant = T[0]
        T = T + dt * (flux[1:] - flux[:-1]) / volume
        t = t + dt
        iterations = iterations + 1
        T_coeur = T[0]

        # Passage du cœur sous 800 °C : instant interpolé à l'intérieur du pas de temps
        if t800 is None and T_coeur_avant >= 800.0 and T_coeur < 800.0:
            t800 = t - dt * (800.0 - T_coeur) / (T_coeur_avant - T_coeur)

        # On garde quelques points pour tracer les courbes de refroidissement
        if profils and iterations % pas_courbe == 0:
            courbe_t.append(t)
            courbe_surface.append(T[-1])
            courbe_coeur.append(T_coeur)

        # Passage du cœur sous 500 °C : le calcul est terminé
        if T_coeur < 500.0:
            t500 = t - dt * (500.0 - T_coeur) / (T_coeur_avant - T_coeur)
            break

    # 5. Dureté à cœur
    t85 = t500 - t800
    HV = durete(t85)
    if not profils:
        return HV

    info = {"t85": t85,
            "duree_s": time.perf_counter() - debut,
            "iterations": iterations,
            "t": np.array(courbe_t),
            "T_surface": np.array(courbe_surface),
            "T_coeur": np.array(courbe_coeur)}
    return HV, info
