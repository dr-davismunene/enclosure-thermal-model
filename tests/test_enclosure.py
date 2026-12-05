import numpy as np
import pytest

from enclosure import Enclosure, compare_to_sensors, solve_steady

AMB = {"left": 25.0, "right": 25.0, "bottom": 25.0, "top": 25.0}


def slab(h1=10.0, h2=40.0, t1=60.0, t2=20.0, k=0.8, width=0.2, power=0.0):
    return Enclosure(width, 0.1, k, {"left": h1, "right": h2, "bottom": 0.0, "top": 0.0},
                     {"left": t1, "right": t2, "bottom": 0.0, "top": 0.0}, source_power=power)


def test_composite_resistance_without_source():
    enc = slab()
    r = solve_steady(enc, nx=50, ny=4)
    flux = (60 - 20) / (1 / 10 + 0.2 / 0.8 + 1 / 40)  # W/m^2
    assert r["losses"]["right"] / 0.1 == pytest.approx(flux, rel=1e-9)
    assert np.allclose(r["T"][0], r["T"][-1])  # insulated top and bottom: no variation in y


def analytic_source_slab(x, q, k, L, h, t_amb):
    """Uniform source in a slab cooled equally on both faces."""
    t_surface = t_amb + q * L / (2 * h)
    return t_surface + q / (2 * k) * (x * (L - x))


def test_uniform_source_matches_analytic_parabola_with_second_order_error():
    L, k, h, q_vol = 0.2, 0.8, 15.0, 2000.0
    errors = []
    for nx in (20, 40, 80):
        enc = Enclosure(L, 0.1, k, {"left": h, "right": h, "bottom": 0, "top": 0},
                        {"left": 25.0, "right": 25.0, "bottom": 0, "top": 0}, source_power=q_vol * L * 0.1)
        r = solve_steady(enc, nx=nx, ny=4)
        errors.append(np.abs(r["T"][0] - analytic_source_slab(r["x"], q_vol, k, L, h, 25.0)).max())
    assert errors[-1] < 0.005  # degrees C, on a 25 degree rise
    assert np.allclose(np.array(errors[:-1]) / np.array(errors[1:]), 4.0, rtol=0.05)


def test_energy_balance_with_local_source():
    enc = Enclosure(0.3, 0.2, 15.0, {"left": 10, "right": 10, "bottom": 5, "top": 20}, AMB,
                    source_power=40.0, source_box=(0.1, 0.2, 0.05, 0.1))
    r = solve_steady(enc, nx=60, ny=40)
    assert sum(r["losses"].values()) == pytest.approx(r["generated"], rel=1e-9)
    assert r["generated"] == pytest.approx(40.0)


def test_stronger_cooling_lowers_peak_temperature():
    peaks = []
    for h in (5.0, 25.0, 50.0):
        enc = Enclosure(0.3, 0.2, 15.0, {s: h for s in AMB}, AMB, source_power=40.0, source_box=(0.1, 0.2, 0.05, 0.1))
        peaks.append(solve_steady(enc, 40, 30)["T_max"])
    assert peaks[0] > peaks[1] > peaks[2] > 25.0


def test_sensor_comparison_recovers_offset():
    enc = Enclosure(0.3, 0.2, 15.0, {s: 10 for s in AMB}, AMB, source_power=40.0, source_box=(0.1, 0.2, 0.05, 0.1))
    r = solve_steady(enc, 60, 40)
    sensors = [(x, y, float(np.interp(x, r["x"], r["T"][np.argmin(abs(r["y"] - y))])) - 0.5)
               for x, y in ((0.05, r["y"][5]), (0.15, r["y"][15]), (0.25, r["y"][30]))]
    out = compare_to_sensors(r, sensors)
    assert out["bias"] == pytest.approx(0.5, abs=1e-6)


def test_source_box_must_contain_cells():
    enc = Enclosure(0.3, 0.2, 15.0, {s: 10 for s in AMB}, AMB, source_power=10.0, source_box=(0.1, 0.1001, 0.1, 0.1001))
    with pytest.raises(ValueError):
        solve_steady(enc, 10, 10)
