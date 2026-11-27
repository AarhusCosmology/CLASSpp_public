"""Vector modes through classy (Cyril Pitrou's, class_public v3.4.0; Khalife & Pitrou 2410.03612):
the C_l of each mode, gauge invariance at low l_max, the k_output columns and the input errors.
The physics is tested in unittests/source/vector_modes_test.cpp."""
import numpy as np
import pytest

import classy

VECTORS = {'output': 'tCl,pCl', 'modes': 'v', 'l_max_vectors': 100}


@pytest.fixture(scope='module')
def three_modes():
    c = classy.Class({'output': 'tCl,pCl', 'modes': 's,v,t', 'r': 0.1, 'r_v': 0.1,
                      'l_max_scalars': 300, 'l_max_vectors': 200, 'l_max_tensors': 200})
    yield c


def test_the_modes_add_up_to_the_total(three_modes):
    total = three_modes.raw_cl(200)
    parts = [three_modes.raw_cl(200, mode=m) for m in ('scalar', 'vector', 'tensor')]
    for key in ('tt', 'ee', 'te', 'bb'):
        assert np.array_equal(total[key], parts[0][key] + parts[1][key] + parts[2][key])
    assert np.array_equal(total['ell'], parts[1]['ell'])
    # vectors make B modes; scalars, unlensed, none
    assert np.all(parts[1]['bb'][2:] > 0.) and np.all(parts[0]['bb'] == 0.)


def test_raw_cl_refuses_a_mode_the_run_lacks():
    c = classy.Class({'output': 'tCl', 'l_max_scalars': 100})
    assert np.array_equal(c.raw_cl(100, mode='scalar')['tt'], c.raw_cl(100)['tt'])
    for mode in ('vector', 'tensors', ''):
        with pytest.raises(ValueError, match='mode is'):
            c.raw_cl(100, mode=mode)


@pytest.mark.parametrize('ic', ['iso', 'oct'])
@pytest.mark.parametrize('hierarchy', ['optimal', 'tam'])
def test_gauge_invariance(ic, hierarchy):
    # measured 2026-11-27: EE and BB 1e-6 to 6e-6 depending on the build (rounding, amplified
    # by the ODE), TT 6e-5 (iso) and 1e-3 (oct), the time sampling of the late temperature source
    cl = {g: classy.Class({**VECTORS, 'ic_v': ic, 'hierarchy': hierarchy, 'gauge': g}).raw_cl(100)
          for g in ('synchronous', 'newtonian')}
    for key, rtol in (('tt', 2e-3), ('ee', 5e-5), ('bb', 5e-5)):
        np.testing.assert_allclose(cl['newtonian'][key][2:], cl['synchronous'][key][2:], rtol=rtol)


def test_k_output_columns():
    c = classy.Class({**VECTORS, 'k_output_values': '0.05'})
    (p,) = c.get_perturbations()['vector']
    for name in ('tau [Mpc]', 'a', 'V (vec. mod.)', 'theta_b', 'delta_v',
                 'T_1', 'T_2', 'E_2', 'B_2', 'N_1', 'N_2', 'N_3'):
        assert np.all(np.isfinite(p[name])), name
    # V starts at 1 and decays
    assert p['V (vec. mod.)'][0] == pytest.approx(1., abs=1e-2)
    assert abs(p['V (vec. mod.)'][-1]) < 1e-6


def test_input_errors():
    with pytest.raises(classy.CosmoSevereError, match='vector initial conditions'):
        classy.Class({**VECTORS, 'ic_v': 'adiabatic'}).raw_cl(100)
    # V is sustained by the free-streaming radiation; without it there is no initial condition
    with pytest.raises(classy.CosmoComputationError, match='free-streaming relativistic'):
        classy.Class({**VECTORS, 'N_ur': 0, 'N_ncdm': 0, 'YHe': 0.245}).raw_cl(100)
