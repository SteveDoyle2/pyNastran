"""
Contains the following atmospheric functions:

 - density = atm_density(alt, mach)
 - mach = atm_mach(alt, velocity)
 - velocity = atm_velocity(alt, mach)
 - pressure = atm_pressure(alt)
 - temperature = atm_temperature(alt)
 - sos = atm_speed_of_sound(alt)
 - mu = atm_dynamic_viscosity_mu(alt)
 - nu = atm_kinematic_viscosity_nu(alt)
 - eas = atm_equivalent_airspeed(alt, mach)
 - alt, mach = get_alt_mach_for_eas_cas(eas, cas)
 - rho, machs, velocity = make_flfacts_alt_sweep_constant_mach(
       mach, alts, eas_limit=1000.,
       alt_units='m', velocity_units='m/s', density_units='kg/m^3',
       eas_units='m/s')
 - rho, machs, velocity = make_flfacts_mach_sweep_constant_alt(
       alt, machs, eas_limit=1000.,
       alt_units='m', velocity_units='m/s', density_units='kg/m^3',
       eas_units='m/s')

All the default units are in English units because the source equations
are in English units.

"""

from __future__ import annotations
import sys
from typing import TYPE_CHECKING
import numpy as np
from pyNastran.utils.convert import (
    convert_altitude,
    convert_density,
    convert_pressure,
    convert_velocity,
    PSF_TO_PA,
    _altitude_factor,
    _pressure_factor,
    _velocity_factor,
)

# from pyNastran.utils import deprecated
if TYPE_CHECKING:  # pragma: no cover
    pass


def get_alt_for_density(
    density: float,
    density_units: str = "slug/ft^3",
    alt0: float = 0.0,
    alt_units: str = "ft",
    nmax: int = 20,
    tol: float = 0.1,
) -> float:
    """
    Gets the altitude associated with a given air density.

    Parameters
    ----------
    density : float
        the air density in slug/ft^3
    density_units : str; default='slug/ft^3'
        the density units; slug/ft^3, slinch/in^3, kg/m^3, g/cm^3, Mg/mm^3
    alt_units : str; default='ft'
        sets the units for the output altitude; ft, m, kft
    nmax : int; default=20
        max number of iterations for convergence
    tol : float; default=0.1
        tolerance in alt_units

    Returns
    -------
    alt : float
        the altitude in feet

    """
    tol = convert_altitude(tol, alt_units, "ft")
    alt0_ft = convert_altitude(alt0, alt_units, "ft")
    dalt = 500.0  # ft
    alt_old = alt0_ft
    alt_final = alt0_ft + 5000.0
    n = 0

    # density_scale = _density_factor(density_units, "slug/ft^3")

    # Newton's method
    alt1 = alt_old
    log_density = np.log(density)
    while abs(alt_final - alt_old) > tol and n < nmax:
        alt_old = alt_final
        alt1 = alt_old
        alt2 = alt_old + dalt
        rho1: float = atm_density(alt1, density_units=density_units)
        rho2: float = atm_density(alt2, density_units=density_units)
        # natural log
        log_rho1 = np.log(rho1)
        log_rho2 = np.log(rho2)
        m = dalt / (log_rho2 - log_rho1)
        alt_final = m * (log_density - log_rho1) + alt1
        n += 1

    if abs(alt_final - alt_old) > tol:
        raise RuntimeError(
            f"Did not converge; Check your units; n=nmax={nmax}\n"
            f"target alt={alt_final} alt_current={alt1}"
        )
    alt_out = convert_altitude(alt_final, "ft", alt_units)
    return alt_out


def get_alt_for_eas_with_constant_mach(
    equivalent_airspeed: float,
    mach: float,
    velocity_units: str = "ft/s",
    alt_units: str = "ft",
    nmax: int = 20,
    tol: float = 0.1,
) -> float:
    """
    Gets the altitude associated with an equivalent airspeed.

    Parameters
    ----------
    equivalent_airspeed : float
        the equivalent airspeed in velocity_units
    mach : float
        the mach to hold constant
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    velocity_units : str; default=ft/s
        the velocity units; ft/s, m/s, in/s, knots
    nmax : int; default=20
        max number of iterations for convergence
    tol : float; default=5.
        tolerance in alt_units

    Returns
    -------
    alt : float
        the altitude in alt units

    """
    equivalent_airspeed = convert_velocity(equivalent_airspeed, velocity_units, "ft/s")
    tol = convert_altitude(tol, alt_units, "ft")
    dalt = 500.0
    alt_old = 0.0
    alt_final = 5000.0
    n = 0

    R = 1716.0
    z0 = 0.0
    T0 = atm_temperature(z0)
    p0 = atm_pressure(z0)
    k = np.sqrt(T0 / p0)
    # print(f'T0 = {T0}')
    # print(f'p0 = {p0}')
    # print(f'k = {k}')
    # eas = a * mach * sqrt((p * T0) / (T * p0)) = a * mach * sqrt(p / T) * k

    log_eas = np.log(equivalent_airspeed)
    # Newton's method
    while abs(alt_final - alt_old) > tol and n < nmax:
        alt_old = alt_final
        alt1 = alt_old
        alt2 = alt_old + dalt
        T1: float = atm_temperature(alt1)
        T2: float = atm_temperature(alt2)
        press1: float = atm_pressure(alt1)
        press2: float = atm_pressure(alt2)
        sos1 = np.sqrt(1.4 * R * T1)
        sos2 = np.sqrt(1.4 * R * T2)
        eas1 = sos1 * mach * np.sqrt(press1 / T1) * k
        eas2 = sos2 * mach * np.sqrt(press2 / T2) * k
        # print(f'alt1 = {alt1}')
        # print(f'alt2 = {alt2}')
        # print(f'eas1 = {eas1}')
        # print(f'eas2 = {eas2}')
        # print('-------')
        log_eas1 = np.log(eas1)
        log_eas2 = np.log(eas2)
        m = dalt / (log_eas2 - log_eas1)
        alt_final = m * (log_eas - log_eas1) + alt1
        n += 1

    if n > nmax - 1:
        print(f"n = {n}")
    alt_final = convert_altitude(alt_final, "ft", alt_units)
    return alt_final


def get_alt_for_q_with_constant_mach(
    q: float,
    mach: float,
    pressure_units: str = "psf",
    alt_units: str = "ft",
    nmax: int = 20,
    tol: float = 0.1,
) -> float:
    """
    Gets the altitude associated with a dynamic pressure.

    Parameters
    ----------
    q : float
        the dynamic pressure lb/ft^2 (SI=Pa)
    mach : float
        the mach to hold constant
    pressure_units : str; default='psf'
        the pressure units; psf, psi, Pa, kPa, MPa
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    nmax : int; default=20
        max number of iterations for convergence
    tol : float; default=0.1
        tolerance in alt_units

    Returns
    -------
    alt : float
        the altitude in alt_units

    """
    pressure = 2 * q / (1.4 * mach**2)  # gamma = 1.4
    alt = get_alt_for_pressure(
        pressure, pressure_units=pressure_units, alt_units=alt_units, nmax=nmax, tol=tol
    )
    return alt


def get_alt_for_pressure(
    pressure: float,
    pressure_units: str = "psf",
    alt_units: str = "ft",
    nmax: int = 20,
    tol: float = 0.1,
) -> float:
    """
    Gets the altitude associated with a pressure.

    Parameters
    ----------
    pressure : float
        the pressure lb/ft^2 (SI=Pa)
    pressure_units : str; default='psf'
        the pressure units; psf, psi, Pa, kPa, MPa
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    nmax : int; default=20
        max number of iterations for convergence
    tol : float; default=0.1
        altitude tolerance in alt_units

    Returns
    -------
    alt : float
        the altitude in alt_units

    """
    pressure = convert_pressure(pressure, pressure_units, "psf")
    tol = convert_altitude(tol, alt_units, "ft")
    dalt = 500.0
    alt_old = 0.0
    alt_final = 5000.0
    n = 0

    # Newton's method
    log_pressure = np.log(pressure)
    while abs(alt_final - alt_old) > tol and n < nmax:
        alt_old = alt_final
        alt1 = alt_old
        alt2 = alt_old + dalt
        press1 = atm_pressure(alt1)
        press2 = atm_pressure(alt2)
        log_press1 = np.log(press1)
        log_press2 = np.log(press2)
        m = dalt / (log_press2 - log_press1)
        alt_final = m * (log_pressure - log_press1) + alt1
        n += 1

    if n > nmax - 1:
        print(f"n = {n}")
    # if abs(alt_final - alt_old) > tol:
    # raise RuntimeError('Did not converge; Check your units; n=nmax=%s\n'
    #'target alt=%s alt_current=%s' % (nmax, alt_final, alt1))

    alt_final = convert_altitude(alt_final, "ft", alt_units)
    return alt_final


def get_alt_for_mach_eas(
    mach: float,
    eas: float,
    eas_units: str = "knots",
    alt_units: str = "ft",
    nmax: int = 20,
    tol: float = 0.1,
) -> float:
    """
    Gets the altitude associated with an equivalent airspeed.

    Parameters
    ----------
    mach : float
        the Mach number
    eas : float
        the equivalent airspeed in eas_units
    eas_units : str; default='knots'
        the equivalent airspeed units; ft/s, in/s, knots, m/s, cm/s, mm/s
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    nmax : int; default=20
        max number of iterations for convergence
    tol : float; default=0.1
        altitude tolerance in alt_units

    Returns
    -------
    alt : float
        the altitude in alt_units

    """
    eas = convert_velocity(eas, eas_units, "ft/s")
    tol = convert_altitude(tol, alt_units, "ft")
    dalt = 500.0
    alt_old = 0.0
    alt_final = 5000.0
    n = 0

    # Newton's method
    log_eas = np.log(eas)
    while abs(alt_final - alt_old) > tol and n < nmax:
        alt_old = alt_final
        alt1 = alt_old
        alt2 = alt_old + dalt
        eas1 = atm_equivalent_airspeed(alt1, mach, alt_units="ft", eas_units="ft/s")
        eas2 = atm_equivalent_airspeed(alt2, mach, alt_units="ft", eas_units="ft/s")
        log_eas1 = np.log(eas1)
        log_eas2 = np.log(eas2)

        # y = (y2-y1)/(x2-x1)*(x-x1) + y1
        # y = m * (x-x1) + y1
        m = dalt / (log_eas2 - log_eas1)
        alt_final = m * (log_eas - log_eas1) + alt1
        n += 1

    if n > nmax - 1:
        print(f"n = {n}")
    # if abs(alt_final - alt_old) > tol:
    # raise RuntimeError('Did not converge; Check your units; n=nmax=%s\n'
    #'target alt=%s alt_current=%s' % (nmax, alt_final, alt1))

    alt_final = convert_altitude(alt_final, "ft", alt_units)
    return alt_final


def get_alt_for_cas_mach(
    calibrated_airspeed: float,
    mach: float,
    cas_units: str = "ft/s",
    alt_units: str = "ft",
    nmax: int = 20,
    tol: float = 0.1,
) -> float:
    """
    Gets the altitude associated with a calibrated airspeed.

    Parameters
    ----------
    calibrated_airspeed : float
        the calibrated airspeed in velocity_units
    mach : float
        the mach to hold constant
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    cas_units : str; default=ft/s
        the calibrated airspeed units; ft/s, m/s, in/s, knots
    nmax : int; default=20
        max number of iterations for convergence
    tol : float; default=5.
        tolerance in alt_units

    Returns
    -------
    alt : float
        the altitude in alt units

    """
    calibrated_airspeed = convert_velocity(calibrated_airspeed, cas_units, "ft/s")
    tol = convert_altitude(tol, alt_units, "ft")
    dalt = 500.0
    alt_old = 0.0
    alt_final = 5000.0
    n = 0

    log_cas = np.log(calibrated_airspeed)
    # Newton's method
    while abs(alt_final - alt_old) > tol and n < nmax:
        alt_old = alt_final
        alt1 = alt_old
        alt2 = alt_old + dalt

        cas1 = atm_calibrated_airspeed(alt1, mach)
        cas2 = atm_calibrated_airspeed(alt2, mach)
        # print(f'alt1 = {alt1}')
        # print(f'alt2 = {alt2}')
        # print(f'cas1 = {cas1}')
        # print(f'cas2 = {cas2}')
        # print('-------')
        log_cas1 = np.log(cas1)
        log_cas2 = np.log(cas2)
        m = dalt / (log_cas2 - log_cas1)
        alt_final = m * (log_cas - log_cas1) + alt1
        n += 1

    if n > nmax - 1:
        print(f"n = {n}")
    alt_final = convert_altitude(alt_final, "ft", alt_units)
    return alt_final


def get_mach_for_alt_eas(
    alt: float,
    eas: float,
    eas_units: str = "knots",
    alt_units: str = "ft",
    gamma: float = 1.4,
) -> float:
    """
    Gets the altitude associated with an equivalent airspeed.

    Parameters
    ----------
    alt : float
        the altitude in alt_units
    eas : float
        the equivalent airspeed in eas_units
    eas_units : str; default='knots'
        the equivalent airspeed units; ft/s, in/s, knots, m/s, cm/s, mm/s
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    gamma : float; default=1.4
        gas constant

    Returns
    -------
    alt : float
        the altitude in alt_units

    """
    p = atm_pressure(alt, alt_units=alt_units, pressure_units="psf")
    rho0 = atm_density(0.0, alt_units=alt_units, density_units="slug/ft^3")
    vel0 = convert_velocity(eas, eas_units, "ft/s")
    q0 = 0.5 * rho0 * vel0**2

    # q = gamma/2 * p * mach^2
    # 2*q/gamma = p * mach^2
    mach = ((2 * q0) / (gamma * p)) ** 0.5
    return mach


def _feet_to_alt_units(alt_units: str) -> float:
    """helper method"""
    if alt_units == "m":
        factor = 0.3048
    elif alt_units == "ft":
        factor = 1.0
    else:  # pragma: no cover
        raise RuntimeError(f"alt_units={alt_units!r} is not valid; use [m, ft, kft]")
    return factor


def atm_temperature(
    alt: float | np.ndarray, alt_units: str = "ft", temperature_units: str = "R"
) -> float | np.ndarray:
    r"""
    Freestream Temperature \f$ T_{\infty} \f$

    Parameters
    ----------
    alt : float | np.ndarray
        Altitude in alt_units (scalar or array)
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    temperature_units : str; default='R'
        the temperature units; R, K

    Returns
    -------
    T : float | np.ndarray
        temperature in degrees Rankine or Kelvin (SI)

    .. note ::
        from BAC-7006-3352-001-V1.pdf  # Bell Handbook of Aerodynamic Heating\n
        page ~236 - Table C.1\n
        These equations were used because they are valid to 300k ft.\n
        Extrapolation is performed above that.\n
        Accepts numpy arrays; scalar inputs return np.float64.

    """
    z = alt * _altitude_factor(alt_units, "ft")
    T = np.where(
        z < 36151.725,
        518.0 - 0.003559996 * z,
        np.where(
            z < 82344.678,
            389.988,
            np.where(
                z < 155347.756,
                389.988 + 0.0016273286 * (z - 82344.678),
                np.where(
                    z < 175346.171,
                    508.788,
                    np.where(
                        z < 249000.304,
                        508.788 - 0.0020968273 * (z - 175346.171),
                        354.348,
                    ),
                ),
            ),
        ),
    )

    if temperature_units == "R":
        factor = 1.0
    elif temperature_units == "K":
        factor = 5.0 / 9.0
    else:
        raise RuntimeError(
            f"temperature_units={temperature_units!r} is not valid; use [R, K]"
        )

    T2 = T * factor
    return T2


def atm_pressure(
    alt: float | np.ndarray, alt_units: str = "ft", pressure_units: str = "psf"
) -> float | np.ndarray:
    r"""
    Freestream Pressure \f$ p_{\infty} \f$

    Parameters
    ----------
    alt : float | np.ndarray
        Altitude in alt_units (scalar or array)
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    pressure_units : str; default='psf'
        the pressure units; psf, psi, Pa, kPa, MPa

    Returns
    -------
    pressure : float | np.ndarray
        Returns pressure in pressure_units

    .. note ::
        from BAC-7006-3352-001-V1.pdf  # Bell Handbook of Aerodynamic Heating\n
        page ~236 - Table C.1\n
        These equations were used b/c they are valid to 300k ft.\n
        Extrapolation is performed above that.\n
        Accepts numpy arrays; scalar inputs return np.float64.\n
        Log arguments are clipped to avoid RuntimeWarnings from
        out-of-range np.where branch evaluation.

    """
    z = convert_altitude(alt, alt_units, "ft")
    # np.where evaluates every branch for every element; guard log
    # arguments that go non-positive outside their intended altitude band.
    _log_arg1 = np.clip(1 - 6.8634634e-6 * z, 1e-300, None)
    _log_arg3 = np.clip(1.0 + 4.17276598e-6 * (z - 82344.678), 1e-300, None)
    _log_arg5 = np.clip(1.0 - 4.12122002e-6 * (z - 175346.171), 1e-300, None)
    ln_pressure = np.where(
        z < 36151.725,
        7.657389 + 5.2561258 * np.log(_log_arg1),
        np.where(
            z < 82344.678,
            6.158411 - 4.77916918e-5 * (z - 36151.725),
            np.where(
                z < 155347.756,
                3.950775 - 11.3882724 * np.log(_log_arg3),
                np.where(
                    z < 175346.171,
                    0.922461 - 3.62635373e-5 * (z - 155347.756),
                    np.where(
                        z < 249000.304,
                        0.197235 + 8.7602095 * np.log(_log_arg5),
                        -2.971785 - 5.1533546650e-5 * (z - 249000.304),
                    ),
                ),
            ),
        ),
    )
    p = np.exp(ln_pressure)

    factor = _pressure_factor("psf", pressure_units)
    return p * factor


def atm_dynamic_pressure(
    alt: float | np.ndarray,
    mach: float | np.ndarray,
    alt_units: str = "ft",
    pressure_units: str = "psf",
) -> float | np.ndarray:
    r"""
    Freestream Dynamic Pressure  \f$ q_{\infty} \f$

    Parameters
    ----------
    alt : float | np.ndarray
        Altitude in alt_units (scalar or array)
    mach : float | np.ndarray
        Mach Number \f$ M \f$ (scalar or array)
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    pressure_units : str; default='psf'
        the pressure units; psf, psi, Pa, kPa, MPa

    Returns
    -------
    dynamic_pressure : float | np.ndarray
        Returns dynamic pressure in pressure_units

    The common method that requires many calculations...
    \f[  \large q = \frac{1}{2} \rho V^2  \f]
    \f[  \large p = \rho R T  \f]
    \f[  \large M = \frac{V}{a}  \f]
    \f[  \large a = \sqrt{\gamma R T}  \f]
    so...
    \f[  \large q = \frac{\gamma}{2} p M^2  \f]

    """
    z = alt * _altitude_factor(alt_units, "ft")
    p = atm_pressure(z)
    q = 0.7 * p * mach**2

    factor = _pressure_factor("psf", pressure_units)
    q2 = q * factor
    return q2


def atm_speed_of_sound(
    alt: float | np.ndarray,
    alt_units: str = "ft",
    velocity_units: str = "ft/s",
    gamma: float = 1.4,
) -> float | np.ndarray:
    r"""
    Freestream Speed of Sound  \f$ a_{\infty} \f$

    Parameters
    ----------
    alt : float | np.ndarray
        Altitude in alt_units (scalar or array)
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    velocity_units : str; default='ft/s'
        the velocity units; ft/s, m/s, in/s, knots
    gamma: float; default=1.4
        the specific heat ratio Cp/Cv; gamma=1.4 for air

    Returns
    -------
    speed_of_sound, a : float | np.ndarray
        Returns speed of sound in velocity_units

    \f[  \large a = \sqrt{\gamma R T}  \f]

    """
    # converts everything to English units first
    z = alt * _altitude_factor(alt_units, "ft")
    T = atm_temperature(z)
    R = 1716.0  # 1716.59, dir air, R=287.04 J/kg*K

    a = (gamma * R * T) ** 0.5
    factor = _velocity_factor("ft/s", velocity_units)  # ft/s to m/s
    a2 = a * factor
    return a2


def atm_velocity(
    alt: float | np.ndarray,
    mach: float | np.ndarray,
    alt_units: str = "ft",
    velocity_units: str = "ft/s",
) -> float | np.ndarray:
    r"""
    Freestream Velocity  \f$ V_{\infty} \f$

    Parameters
    ----------
    alt : float | np.ndarray
        altitude in alt_units (scalar or array)
    mach : float | np.ndarray
        Mach Number \f$ M \f$ (scalar or array)
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    velocity_units : str; default='ft/s'
        the velocity units; ft/s, m/s, in/s, knots

    Returns
    -------
    velocity : float | np.ndarray
        Returns velocity in velocity_units

    \f[ \large V = M a \f]

    """
    a = atm_speed_of_sound(alt, alt_units=alt_units, velocity_units=velocity_units)
    V = mach * a  # units=ft/s or m/s
    return V


def atm_equivalent_airspeed(
    alt: float | np.ndarray,
    mach: float | np.ndarray,
    alt_units: str = "ft",
    eas_units: str = "ft/s",
) -> float | np.ndarray:
    """
    Freestream equivalent airspeed

    Parameters
    ----------
    alt : float | np.ndarray
        altitude in alt_units (scalar or array)
    mach : float | np.ndarray
        Mach Number \f$ M \f$ (scalar or array)
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    eas_units : str; default='ft/s'
        the equivalent airspeed units; ft/s, in/s, knots, m/s, cm/s, mm/s

    Returns
    -------
    eas : float | np.ndarray
        equivalent airspeed in eas_units

    EAS = TAS * sqrt(rho/rho0)
    p = rho * R * T
    rho = p/(RT)
    rho/rho0 = p/T * T0/p0
    TAS = a * M
    EAS = a * M * sqrt(p/T * T0/p0)
    EAS = a * M * sqrt(p*T0 / (T*p0))

    """
    z = convert_altitude(alt, alt_units, "ft")
    a = atm_speed_of_sound(z)
    # V = mach * a # units=ft/s or m/s

    z0 = 0.0
    T0 = atm_temperature(z0)
    p0 = atm_pressure(z0)

    T = atm_temperature(z)
    p = atm_pressure(z)

    eas = a * mach * np.sqrt((p * T0) / (T * p0))
    eas2 = convert_velocity(eas, "ft/s", eas_units)
    return eas2


def pitot_pressure_ratio(mach: float | np.ndarray) -> float | np.ndarray:
    """
    Pitot total pressure over static pressure, p_t2/p, for air (gamma=1.4)

    Parameters
    ----------
    mach : float | np.ndarray
        Mach number

    Returns
    -------
    ratio : float | np.ndarray
        p_t2/p (same shape as mach)

    Notes
    -----
    Subsonic (|M| <= 1), isentropic: p_t2/p = (1 + 0.2 M^2)^3.5.
    Supersonic, the probe sees the total pressure behind a normal shock
    (Rayleigh pitot formula, NACA Report 1135, eq. 100)::

        p_t2/p = ((g+1)^2 M^2 / (4 g M^2 - 2 (g-1)))^(g/(g-1)) (1 - g + 2 g M^2)/(g+1)
               = (5.76 M^2 / (5.6 M^2 - 0.8))^3.5 (2.8 M^2 - 0.4) / 2.4

    Both branches give 1.2^3.5 at M = 1.

    """
    mach_array = np.asarray(mach, dtype="float64")
    shape = mach_array.shape
    mach_array = np.atleast_1d(mach_array)
    m2 = mach_array**2
    ratio = (1.0 + 0.2 * m2) ** 3.5
    sup = m2 > 1.0
    if np.any(sup):
        ms = m2[sup]
        ratio[sup] = (5.76 * ms / (5.6 * ms - 0.8)) ** 3.5 * (2.8 * ms - 0.4) / 2.4
    ratio[np.isinf(mach_array)] = np.inf
    ratio = ratio.reshape(shape)
    return float(ratio) if ratio.ndim == 0 else ratio


def mach_from_pitot_pressure_ratio(ratio: float | np.ndarray) -> float | np.ndarray:
    """
    Mach number from p_t2/p; the inverse of pitot_pressure_ratio

    Parameters
    ----------
    ratio : float | np.ndarray
        pitot total pressure over static pressure (>= 1)

    Returns
    -------
    mach : float | np.ndarray
        Mach number (same shape as ratio)

    Notes
    -----
    Subsonic (ratio <= 1.2^3.5) in closed form, M = sqrt(5 (ratio^(1/3.5) - 1)).
    Supersonic by Newton on ln(p_t2/p), clamped to the bracket
    sqrt(ratio/c_1) <= M <= sqrt(ratio/c_inf), where c_1 = 1.2^3.5 and
    c_inf = (5.76/5.6)^3.5 2.8/2.4 bound (p_t2/p)/M^2 for M >= 1; the
    relation is monotonic, so Newton reaches round-off in a few steps.

    """
    ratio_array = np.asarray(ratio, dtype="float64")
    shape = ratio_array.shape
    ratio_array = np.atleast_1d(ratio_array)
    with np.errstate(invalid="ignore"):
        mach = np.sqrt(5.0 * (ratio_array ** (1.0 / 3.5) - 1.0))
    r_sonic = 1.2**3.5
    sup = ratio_array > r_sonic
    if np.any(sup):
        rs = ratio_array[sup]
        c_inf = (5.76 / 5.6) ** 3.5 * 2.8 / 2.4
        lo = np.sqrt(rs / r_sonic)
        hi = np.sqrt(rs / c_inf)
        m = 0.5 * (lo + hi)
        target = np.log(rs)
        finite = np.isfinite(rs)
        for _ in range(50):
            m2 = m**2
            f = 3.5 * np.log(5.76 * m2 / (5.6 * m2 - 0.8)) + np.log((2.8 * m2 - 0.4) / 2.4) - target
            dfdm = 3.5 * (2.0 / m - 11.2 * m / (5.6 * m2 - 0.8)) + 5.6 * m / (2.8 * m2 - 0.4)
            step = np.where(finite, f / dfdm, 0.0)
            m = np.minimum(np.maximum(m - step, lo), hi)
            if np.all(np.abs(step) <= 8.0 * np.spacing(m)):
                break
        m[~finite] = np.inf
        mach[sup] = m
    mach = mach.reshape(shape)
    return float(mach) if mach.ndim == 0 else mach


def atm_calibrated_airspeed(
    alt: float | np.ndarray,
    mach: float | np.ndarray,
    alt_units: str = "ft",
    cas_units: str = "ft/s",
) -> float | np.ndarray:
    """
    Calibrated airspeed

    Parameters
    ----------
    alt : float | np.ndarray
        altitude in alt_units (scalar or array)
    mach : float | np.ndarray
        Mach Number \f$ M \f$ (scalar or array)
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    cas_units : str; default='ft/s'
        the calibrated airspeed units; ft/s, in/s, knots, m/s, cm/s, mm/s

    Returns
    -------
    cas : float | np.ndarray
        Calibrated airspeed in cas_units

    Notes
    -----
    qc = p (p_t2/p(M) - 1); CAS = a0 M_pitot(qc/p0 + 1), with the
    isentropic pitot relation for M <= 1 and the Rayleigh normal-shock
    pitot formula above (see pitot_pressure_ratio); the inversion uses the
    same relation, so CAS > a0 is also on the normal-shock branch.

    https://aerotoolbox.com/airspeed-conversions/
    """
    z = convert_altitude(alt, alt_units, "ft")
    p0 = atm_pressure(0.0)  # psf
    p = atm_pressure(z)  # psf
    # rho = atm_density(alt)
    # rho0 = atm_density(0.)
    # a0 = atm_speed_of_sound(0., alt_units='ft', velocity_units=cas_units)
    # a = atm_speed_of_sound(z, alt_units='ft', velocity_units=cas_units)
    # q1 = 1.4/2 * p * mach**2  # psf
    # q2 = atm_dynamic_pressure(alt, mach, alt_units=alt_units, pressure_units='psf')
    # assert np.allclose(q1, q2)

    # veas = np.sqrt(2*q1/rho0)
    # veas_units1 = a0 * mach * np.sqrt(p/p0)
    # veas_units2 = convert_velocity(veas, 'ft/s', cas_units)

    a0 = atm_speed_of_sound(0.0, velocity_units=cas_units)
    qc = p * (pitot_pressure_ratio(mach) - 1)
    mach_comp = mach_from_pitot_pressure_ratio(qc / p0 + 1)
    vcas = a0 * mach_comp  # cas_units b/c a0

    # tas = a * mach
    # eas = a0 * mach * np.sqrt(p / p0)
    return vcas


def get_mach_for_alt_cas(
    alt: float, vcas: float, alt_units: str = "ft", cas_units: str = "ft/s"
):
    """
    Get Mach Number from calibrated airspeed

    Parameters
    ----------
    alt : float
        Altitude in alt_units
    vcas : float
        Calibrated airspeed in cas_units
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    cas_units : str; default='ft/s'
        the calibrated airspeed units; ft/s, in/s, knots, m/s, cm/s, mm/s

    Returns
    -------
    alt : float
        Altitude in alt_units

    Notes
    -----
    Inverse of atm_calibrated_airspeed (same pitot relation, including the
    normal shock above Mach 1)::

        qc = p0 (p_t2/p(CAS/a0) - 1) = p (p_t2/p(M) - 1)
    """
    z = convert_altitude(alt, alt_units, "ft")
    p0 = atm_pressure(0.0)  # psf
    p = atm_pressure(z)  # psf
    a0 = atm_speed_of_sound(0.0, velocity_units=cas_units)

    mach_comp = vcas / a0
    qc = p0 * (pitot_pressure_ratio(mach_comp) - 1)
    mach = mach_from_pitot_pressure_ratio(qc / p + 1)
    return mach


def get_alt_mach_for_eas_cas(
    equivalent_airspeed: float,
    calibrated_airspeed: float,
    eas_units: str = "ft/s",
    cas_units: str = "ft/s",
    alt_units: str = "ft",
    tol: float = 1e-12,
) -> tuple[float, float]:
    """
    Gets the altitude and Mach number for an equivalent and calibrated
    airspeed.

    Parameters
    ----------
    equivalent_airspeed : float
        the equivalent airspeed in eas_units
    calibrated_airspeed : float
        the calibrated airspeed in cas_units
    eas_units / cas_units : str; default='ft/s'
        the airspeed units; ft/s, in/s, knots, m/s, cm/s, mm/s
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    tol : float; default=1e-12
        Mach number tolerance

    Returns
    -------
    alt : float
        the altitude in alt_units (negative = below sea level)
    mach : float
        the Mach number

    EAS sets the dynamic pressure and CAS sets the impact pressure (same
    pitot relation as atm_calibrated_airspeed, normal shock above Mach 1):
        q  = 1/2 * rho0 * eas^2 = gamma/2 * p * M^2
        qc = p0 * (p_t2/p(cas/a0) - 1) = p * (p_t2/p(M) - 1)
    Their ratio only depends on Mach, so
        qc/q = (p_t2/p(M) - 1) / (0.7*M^2)
    is solved for M (it increases monotonically from 1 at M=0 to
    (5.76/5.6)^3.5 (2.8/2.4) / 0.7 = 1.8394 as M -> infinity), then
        p = q / (0.7*M^2) -> alt

    .. note ::
        At sea level CAS = EAS; the difference grows with Mach and
        altitude. At low speed the difference is small, so a small error
        in either airspeed gives a large altitude error.

    """
    eas = convert_velocity(equivalent_airspeed, eas_units, "ft/s")
    cas = convert_velocity(calibrated_airspeed, cas_units, "ft/s")
    if eas <= 0.0 or cas <= 0.0:
        raise ValueError(
            f"eas={equivalent_airspeed} and cas={calibrated_airspeed} must be > 0"
        )
    p0 = atm_pressure(0.0)  # psf
    a0 = atm_speed_of_sound(0.0)  # ft/s

    q = 0.7 * p0 * (eas / a0) ** 2
    qc = p0 * (pitot_pressure_ratio(cas / a0) - 1.0)
    ratio = qc / q
    if ratio < 1.0:
        raise ValueError(
            f"eas={equivalent_airspeed} {eas_units} is too large for "
            f"cas={calibrated_airspeed} {cas_units}; impact pressure qc={qc:g} psf "
            f"must be >= dynamic pressure q={q:g} psf"
        )

    ratio_max = (5.76 / 5.6) ** 3.5 * (2.8 / 2.4) / 0.7  # M -> infinity
    if ratio >= ratio_max:
        raise ValueError(
            f"cas={calibrated_airspeed} {cas_units} is too large for "
            f"eas={equivalent_airspeed} {eas_units}; qc/q={ratio:g} must be < {ratio_max:.6f}"
        )

    def ratio_func(mach: float) -> float:
        msq = mach**2
        return (pitot_pressure_ratio(mach) - 1.0) / (0.7 * msq)

    # bracket, then bisect (ratio_func is monotonic)
    mach_low = 0.0
    mach_high = 1.0
    while ratio_func(mach_high) < ratio:
        mach_low = mach_high
        mach_high *= 2.0
        if mach_high > 1000.0:  # pragma: no cover
            raise ValueError(f"no Mach number found for qc/q={ratio}")
    while mach_high - mach_low > tol:
        mach = 0.5 * (mach_low + mach_high)
        if mach == 0.0 or ratio_func(mach) < ratio:
            mach_low = mach
        else:
            mach_high = mach
    mach = 0.5 * (mach_low + mach_high)

    pressure = q / (0.7 * mach**2)
    alt = get_alt_for_pressure(
        pressure,
        pressure_units="psf",
        alt_units=alt_units,
        tol=convert_altitude(1e-4, "ft", alt_units),
    )
    return alt, mach


# def cas_to_alt_with_constant_mach(
#        vcas: float, mach: float,
#        alt_units: str='ft', cas_units: str='ft/s'):
#    cas = convert_velocity(vcas, cas_units, 'ft/s')
#
#    alt0 = 0.
#
#    return alt


def atm_mach(
    alt: float | np.ndarray,
    V: float | np.ndarray,
    alt_units: str = "ft",
    velocity_units: str = "ft/s",
) -> float | np.ndarray:
    r"""
    Freestream Mach Number

    Parameters
    ----------
    alt : float | np.ndarray
        altitude in alt_units (scalar or array)
    V : float | np.ndarray
        Velocity in velocity_units (scalar or array)
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    velocity_units : str; default='ft/s'
        the velocity units; ft/s, in/s, knots, m/s, cm/s, mm/s

    Returns
    -------
    mach : float | np.ndarray
        Mach Number \f$ M \f$

    \f[ \large M = \frac{V}{a} \f]

    """
    a = atm_speed_of_sound(alt, alt_units=alt_units, velocity_units=velocity_units)
    mach = V / a
    return mach


def atm_density(
    alt: float | np.ndarray,
    R: float = 1716.0,
    alt_units: str = "ft",
    density_units: str = "slug/ft^3",
) -> float | np.ndarray:
    r"""
    Freestream Density   \f$ \rho_{\infty} \f$

    Parameters
    ----------
    alt : float | np.ndarray
        altitude in feet or meters (scalar or array)
    R : float; default=1716.
        gas constant for air in english units (???)
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    density_units : str; default='slug/ft^3'
        the density units; slug/ft^3, slinch/in^3, kg/m^3, g/cm^3, Mg/mm^3

    Returns
    -------
    rho : float | np.ndarray
        density \f$ \rho \f$ in density_units

    Based on the formula P=pRT
    \f[ \large \rho=\frac{p}{R T} \f]

    """
    z = convert_altitude(alt, alt_units, "ft")
    P: float = atm_pressure(z)
    T: float = atm_temperature(z)

    rho = P / (R * T)
    rho2 = convert_density(rho, "slug/ft^3", density_units)
    return rho2


def atm_kinematic_viscosity_nu(
    alt: float | np.ndarray, alt_units: str = "ft", visc_units: str = "ft^2/s"
) -> float | np.ndarray:
    r"""
    Freestream Kinematic Viscosity \f$ \nu_{\infty} \f$

    Parameters
    ----------
    alt : float | np.ndarray
        Altitude in alt_units (scalar or array)
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    visc_units : str; default='slug/ft^3'
        the kinematic viscosity units; ft^2/s, m^2/s

    Returns
    -------
    nu : float | np.ndarray
        kinematic viscosity \f$ \nu_{\infty} \f$ in visc_units

    \f[ \large \nu = \frac{\mu}{\rho} \f]

    .. seealso::  sutherland_viscoscity
    .. todo:: better debug

    """
    z = alt * _altitude_factor(alt_units, "ft")
    rho = atm_density(z)
    mu = atm_dynamic_viscosity_mu(z)
    nu = mu / rho

    if visc_units == "ft^2/s":
        factor = 1.0
    elif visc_units == "m^2/s":
        factor = 0.3048**2  # ft^2/s -> m^2/s
    else:  # pragma: no cover
        raise NotImplementedError(f"visc_units={visc_units!r}; use [m^2/s, ft^2/s]")
    return nu * factor


def atm_dynamic_viscosity_mu(
    alt: float | np.ndarray, alt_units: str = "ft", visc_units: str = "(lbf*s)/ft^2"
) -> float | np.ndarray:
    r"""
    Freestream Dynamic Viscosity  \f$ \mu_{\infty} \f$

    Parameters
    ----------
    alt : float | np.ndarray
        Altitude in alt_units (scalar or array)
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    visc_units : str; default='(lbf*s)/ft^2'
        the viscosity units; (lbf*s)/ft^2, (N*s)/m^2, Pa*s, psf*s

    Returns
    -------
    mu : float | np.ndarray
        dynamic viscosity  \f$ \mu_{\infty} \f$ in (lbf*s)/ft^2 or (N*s)/m^2 (SI)

    .. seealso::  sutherland_viscoscity

    """
    z = alt * _altitude_factor(alt_units, "ft")
    T = atm_temperature(z)
    mu = sutherland_viscoscity(T)  # (lbf*s)/ft^2

    # same units as pressure, except multiplied by seconds
    if visc_units in {"(lbf*s)/ft^2", "psf*s"}:
        factor = 1.0
    elif visc_units in {"(N*s)/m^2", "Pa*s"}:
        factor = PSF_TO_PA
    else:  # pragma: no cover
        raise NotImplementedError(
            f"visc_units={visc_units!r}; use [(N*s)/m^2, Pa*s, (lbf*s)/ft^2]"
        )
    return mu * factor


def atm_unit_reynolds_number(
    alt: float | np.ndarray,
    mach: float | np.ndarray,
    alt_units: str = "ft",
    reynolds_units: str = "1/ft",
) -> float | np.ndarray:
    r"""
    Returns the Reynolds Number per unit length.

    Parameters
    ----------
    alt : float | np.ndarray
        Altitude in alt_units (scalar or array)
    mach : float | np.ndarray
        Mach Number \f$ M \f$ (scalar or array)
    alt_units : str; default='ft'
        the altitude units; ft, kft, m, km
    reynolds_units : str; default='1/ft'
        the unit reynolds units; 1/ft, 1/m, 1/in

    Returns
    -------
    ReynoldsNumber/L : float | np.ndarray
        the Reynolds Number per unit length

    \f[ \large Re_L = \frac{ \rho V}{\mu} = \frac{p M a}{\mu R T} \f]

    .. note ::
        this version of Reynolds number directly calculates the base quantities, so multiple
        calls to atm_press and atm_temp are not made

    """
    z = alt * _altitude_factor(alt_units, "ft")
    gamma = 1.4
    R = 1716.0
    p = atm_pressure(z)
    T = atm_temperature(z)
    mu = sutherland_viscoscity(T)

    # a = (gamma * R * T) ** 0.5
    # ReL = p * a * mach / (mu * R * T)
    ReL = p * mach / mu * (gamma / (R * T)) ** 0.5

    ReL *= _reynolds_factor("1/ft", reynolds_units)
    return ReL


def _reynolds_factor(reynolds_units_in: str, reynolds_units_out: str) -> float:
    """helper method"""
    factor = 1.0
    # units to 1/feet
    if reynolds_units_in == "1/m":
        factor *= 0.3048
    elif reynolds_units_in == "1/ft":
        pass
    elif reynolds_units_in == "1/in":
        factor *= 12.0
    else:
        msg = f"reynolds_units_in={reynolds_units_in!r} is not valid; use [1/ft, 1/m, 1/in]"
        raise RuntimeError(msg)

    # 1/ft to 1/m
    if reynolds_units_out == "1/m":
        factor /= 0.3048
    elif reynolds_units_out == "1/ft":
        pass
    elif reynolds_units_out == "1/in":
        factor /= 12.0
    else:
        msg = f"reynolds_units_out={reynolds_units_out!r} is not valid; use [1/m, 1/in, 1/ft]"
        raise RuntimeError(msg)
    return factor


def sutherland_viscoscity(T: float | np.ndarray) -> float | np.ndarray:
    r"""
    Helper function that calculates the dynamic viscosity \f$ \mu \f$ of air at
    a given temperature.

    Parameters
    ----------
    T : float | np.ndarray
        Temperature T is in Rankine (scalar or array)

    Returns
    -------
    mu : float | np.ndarray
       dynamic viscosity  \f$ \mu \f$ of air in (lbf*s)/ft^2

    .. note ::
        prints a warning if T>5400 deg R

    Sutherland's Equation\n
    From Aerodynamics for Engineers 4th Edition\n
    John J. Bertin 2002\n
    page 6 eq 1.5b\n

    """
    if np.any(np.asarray(T) < 0):
        raise ValueError(f"Temperature must be >= 0 Rankine: got T={T}")
    if np.any(np.asarray(T) > 5400.0):
        msg = f"WARNING:  viscosity - Temperature is too large (T>5400 R) T={T}\n"
        sys.stderr.write(msg)
    viscosity = np.where(
        T < 225.0,
        8.0382436e-10 * T,
        2.27e-8 * (T**1.5) / (T + 198.6),
    )
    if np.ndim(T) == 0:
        return float(viscosity)
    return viscosity


def create_atmosphere_table(
    quantities: list[str],
    mach: float,
    alt_min: float,
    alt_max: float,
    nalt: int = 0,
    dalt: float = 0.0,
    alt_units: str = "ft",
    density_units: str = "slug/ft^3",
    pressure_units: str = "psf",
    temperature_units: str = "R",
    velocity_units: str = "ft/s",
    dynamic_viscosity_units: str = "(lbf*s)/ft^2",
) -> np.array:
    """

    Parameters
    ----------
    quantities list[str]
    alt_min : float
    alt_max : float
    nalt : int
    dalt : float
    alt_units : str; default='m'
        the altitude units; ft, kft, m, km
    velocity_units : str; default='m/s'
        the velocity units; ft/s, m/s, in/s, knots
    density_units : str; default='kg/m^3'
        the density units; slug/ft^3, slinch/in^3, kg/m^3, g/cm^3, Mg/mm^3
    pressure_units : str; default='psf'
        the pressure units; psf, psi, Pa, kPa, MPa
    temperature_units : str; default='R'
        the temperature units; R, K
    dynamic_viscosity_units : str; default='(lbf*s)/ft^2'
        the dynamic viscosity, mu; (lbf*s)/ft^2, (N*s)/m^2, Pa*s, psf*s

    out = create_atmosphere_table(
         quantities, mach,
         alt_min=0, alt_max=10000, dalt=1000.)
    out[:, 0]  # alt
    [0, 1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000]

    """
    allowed_quantities = [
        "density",
        "pressure",
        "temperature",
        "velocity",
        "speed_of_sound",
        "dynamic_viscosity",
        "calibrated_airspeed",
        "equivalent_airspeed",
    ]
    for quantity in quantities:
        assert quantity in allowed_quantities, (
            f"{quantity} is not a valid quantity; use {allowed_quantities}"
        )
    assert nalt == 0 or dalt == 0.0, f"nalt={nalt} dalt={dalt}"
    assert nalt > 0 or dalt > 0.0, f"nalt={nalt} dalt={dalt}"
    if nalt == 0:
        alts = np.arange(alt_min, alt_max + dalt, dalt)
    else:
        alts = np.linspace(alt_min, alt_max, num=nalt)

    out_list = [alts]
    R = 1716.0  # english
    for quantity in quantities:
        if quantity == "density":
            out = atm_density(alts, R, alt_units=alt_units, density_units=density_units)
        elif quantity == "pressure":
            out = atm_pressure(alts, alt_units=alt_units, pressure_units=pressure_units)
        elif quantity == "temperature":
            out = atm_temperature(
                alts, alt_units=alt_units, temperature_units=temperature_units
            )
        elif quantity == "speed_of_sound":
            out = atm_speed_of_sound(
                alts, alt_units=alt_units, velocity_units=velocity_units
            )
        elif quantity == "dynamic_viscosity":
            out = atm_dynamic_viscosity_mu(
                alts, alt_units=alt_units, visc_units=dynamic_viscosity_units
            )
        elif quantity == "velocity":
            out = atm_velocity(
                alts, mach, alt_units=alt_units, velocity_units=velocity_units
            )
        elif quantity == "calibrated_airspeed":
            out = atm_calibrated_airspeed(
                alts, mach, alt_units=alt_units, cas_units=velocity_units
            )
        elif quantity == "equivalent_airspeed":
            out = atm_equivalent_airspeed(
                alts, mach, alt_units=alt_units, eas_units=velocity_units
            )
        else:  # pragma: no cover
            raise NotImplementedError(quantity)
        out_list.append(np.asarray(out, dtype="float64"))

    out_array = np.column_stack(out_list)
    return out_array


# ---------------------------------------------
def eas_from_alts_machs(
    alts: list[float] | np.ndarray,
    machs: list[float] | np.ndarray,
    alt_units: str = "ft",
    eas_units: str = "knots",
) -> np.ndarray:
    return atm_equivalent_airspeed(
            np.asarray(alts, dtype=float),
            np.asarray(machs, dtype=float),
            alt_units=alt_units,
            eas_units=eas_units,
    )


# ---------------------------------------------
def constant_mach_line_alt1_alt2(
    mach: float,
    alt0: float,
    alt1: np.ndarray,
    num: int = 20,
    alt_units: str = "ft",
    eas_units: str = "knots",
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """creates a constant mach line between two altitutdes"""
    machs = np.ones(num) * mach
    alts = np.linspace(alt0, alt1, num=num)
    eas = eas_from_alts_machs(alts, machs, alt_units=alt_units, eas_units=eas_units)
    return machs, alts, eas


def constant_alt_line_alt_mach(
    alt: float,
    mach0: float,
    mach1: np.ndarray,
    num: int = 20,
    alt_units: str = "ft",
    eas_units: str = "knots",
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """creates a constant altitude line between two mach numbers"""
    # pressure0 = atm_pressure(0., pressure_units='psf')
    alts = np.ones(num) * alt
    # pressure = np.array([atm_pressure(alt, pressure_units='psf')
    #                      for alt in alts])
    machs = np.linspace(mach0, mach1, num=num)
    eas = eas_from_alts_machs(alts, machs, alt_units=alt_units, eas_units=eas_units)
    return machs, alts, eas


cas_to_mach = get_mach_for_alt_cas
# get_alt_for_mach_q = get_alt_for_q_with_constant_mach
# get_alt_for_mach_eas = get_alt_for_eas_with_constant_mach
