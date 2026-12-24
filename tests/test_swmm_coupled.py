"""The SWMM backend run for real: pyswmm alone, and coupled to ANUGA.

Skips cleanly without pyswmm (and, for the coupled test, ANUGA). SWMM allows one
open simulation per process, so each test closes its own even if it fails.
"""
import numpy as np
import pytest

from anuga_drainage import SwmmBackend, couple_from_inp

pytest.importorskip("pyswmm")

# Two pits joined by a pipe, draining to a free outfall. Ground is at 0 m and
# the inverts are below it. J1's invert is higher than J2's, so a mix-up in the
# order of the junctions shows in the heads.
_INP = """\
[OPTIONS]
FLOW_UNITS           CMS
FLOW_ROUTING         DYNWAVE
LINK_OFFSETS         DEPTH
START_DATE           01/01/2020
START_TIME           00:00:00
END_DATE             01/01/2020
END_TIME             01:00:00
REPORT_STEP          00:01:00
ROUTING_STEP         0:00:01
VARIABLE_STEP        0
ALLOW_PONDING        NO

[JUNCTIONS]
;;Name  Elev  MaxD  InitD  Sur  Apond
J1      -1.0  1.0   0      0    0
J2      -1.2  1.2   0      0    0

[OUTFALLS]
O1      -1.5  FREE         NO

[CONDUITS]
C1      J1    J2    8.0    0.013   0   0   0   0
C2      J2    O1    5.0    0.013   0   0   0   0

[XSECTIONS]
C1      CIRCULAR   0.5   0   0   0   1
C2      CIRCULAR   0.5   0   0   0   1

[COORDINATES]
J1      15.0   5.0
J2       8.0   5.0
O1       3.0   5.0
"""


@pytest.fixture
def inp_path(tmp_path):
    p = tmp_path / "net.inp"
    p.write_text(_INP)
    return str(p)


@pytest.fixture
def backend(inp_path):
    from pyswmm import Simulation
    sim = Simulation(inp_path)
    try:
        sim.start()
        yield SwmmBackend(sim)
    finally:
        sim.close()


def _run(backend, Q_in, steps):
    """Hold Q_in for a number of 1 s steps; return the volume the surface gained."""
    gained = np.zeros(len(Q_in))
    for _ in range(steps):
        backend.step(Q_in, 1.0)
        gained += backend.anuga_flux(Q_in, 1.0)
    return gained


def test_inflow_passes_through_to_the_outfall(backend):
    np.testing.assert_allclose(backend.get_heads(), [-1.0, -1.2], atol=1e-6)

    gained = _run(backend, np.array([0.05, 0.0]), 120)

    # Below capacity: the network takes all of it, at J1 only.
    np.testing.assert_allclose(gained, [-6.0, 0.0], atol=0.1)
    assert backend.outfall_volume() > 4.0
    residual = backend.pipe_volume() - (-gained.sum() - backend.outfall_volume())
    assert abs(residual) < 0.05 * 6.0


def test_flooding_is_returned_to_the_surface(backend):
    # Far more than a 0.5 m pipe carries: J1 floods, and the surface must be
    # charged only for what stayed in the network.
    gained = _run(backend, np.array([3.0, 0.0]), 60)

    taken = -gained.sum()
    assert 0.0 < taken < 0.75 * 180.0
    residual = backend.pipe_volume() - (taken - backend.outfall_volume())
    assert abs(residual) < 0.05 * taken


def test_couple_from_inp_swmm(inp_path):
    anuga = pytest.importorskip("anuga")

    domain = anuga.rectangular_cross_domain(20, 10, len1=20.0, len2=10.0)
    domain.set_store(False)
    domain.set_quantity("elevation", 0.0)
    domain.set_quantity("stage", 0.3)
    Br = anuga.Reflective_boundary(domain)
    domain.set_boundary({"left": Br, "right": Br, "top": Br, "bottom": Br})
    before = domain.get_water_volume()

    c = couple_from_inp(domain, inp_path, backend="swmm", manhole_area=0.5, time_average=1.0)
    try:
        assert list(c.inlets) == ["J1", "J2"]
        c.add_volume_balance()
        for _ in domain.evolve(yieldstep=1.0, finaltime=30.0):
            c.step(1.0)
        records = {r.t: r for r in c.volume_balance.records}
        outfall = c.backend.outfall_volume()
    finally:
        c.close()

    assert before - domain.get_water_volume() > 1.0     # the pond drains into the pits
    assert outfall > 0.5                                # and out of the network
    assert max(abs(r.R_anuga) for r in records.values()) < 1e-6
    assert max(abs(r.R_couple) for r in records.values()) < 1e-6
    # SWMM's own balance is out by a cubic metre or so while the empty pipes
    # fill, in the first few seconds. After that it must stay small against
    # the water passing through.
    passed = records[15.0].V_anuga - records[30.0].V_anuga
    assert passed > 5.0
    assert abs(records[30.0].R_pipe - records[15.0].R_pipe) < 0.05 * passed
