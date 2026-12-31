"""The scenarios of test_class.py, of the nightly memory checks and of the carousel.

A scenario is one input to CLASS: a model combined with an output setting.

* MODELS: what is in the universe and how it is computed. A new species or input gets one entry
  here, and every test below then runs it. test_scenarios.py fails when a species has none.
* The output settings: which spectra, non-linear corrections, lensing and modes.

Not every model meets every output setting on every occasion, since that grows as the product of
the two. TEST_LEVEL chooses:

    0   LambdaCDM with all combinations of outputs, non-linear corrections and lensing
    1   the same for massive neutrinos (every push)
    2   every model with the KEY_SETTINGS, tensor modes, and a few COMBINATIONS of models (pull requests)
    3   every model with more settings: a third each of COVERING, a short list in which every pair of
        choices occurs (nightly)

With CAROUSEL=seed, test_class.py runs random combinations of models instead (every night, see
.github/workflows/carousel.yml).
Design: docs/superpowers/specs/2026-12-26-scenario-coverage-design.md.
"""
import itertools
import random


class Model:
    """Input parameters of a model. `species`: the types (kTypeName in species/*.h) it covers beyond
    LambdaCDM's. `without`: the settings it refuses, {tensors or hmcode: reason}."""

    def __init__(self, parameters, species=(), without=None):
        self.parameters = parameters
        self.species = species
        self.without = without or {}

    def allows(self, setting):
        return not any(refuses(setting) for refuses in self.without)


def tensors(setting):
    return 't' in setting.get('modes', 's')


def hmcode(setting):
    return setting.get('non linear') == 'hmcode'


HMCODE_DARK_ENERGY = {hmcode: 'HMcode 2020 knows no dark energy beside Lambda and the fluid'}
NO_TENSORS = {tensors: 'the tensor modes of modified gravity are not implemented'}

# LambdaCDM's own species: every scenario has them.
LCDM_SPECIES = ('photons', 'baryons', 'cdm', 'ur', 'lambda')

MODELS = {
    'LCDM': Model({}),

    # Neutrinos and other massive relics
    'Mnu_degenerate': Model({'N_ur': 0.0, 'N_ncdm': 1, 'm_ncdm': 0.06, 'deg_ncdm': 3.0}, ['ncdm_standard']),
    'Mnu': Model({'N_ur': 1.5, 'N_ncdm': 1, 'm_ncdm': 0.03, 'deg_ncdm': 1.5}, ['ncdm_standard']),
    'greybody': Model({'N_ur': 2.0308, 'gb.type': 'ncdm_greybody', 'gb.parameterization': 'direct',
                       'gb.alpha': 2.5, 'gb.q0': 1.3, 'gb.x': 0.8, 'gb.m': 0.1}, ['ncdm_greybody']),
    'thermal_axion': Model({'ax.type': 'ncdm_axion', 'ax.m': 0.5, 'ax.gstar_dec': 30}, ['ncdm_axion']),
    'self_interacting_nu': Model({'N_ur': 0.0, 'nu.type': 'ncdm_self_interacting', 'nu.m': 0.06, 'nu.deg': 3,
                                  'nu.log10G_eff': -2.0}, ['ncdm_self_interacting']),
    'majoron': Model({'N_ur': 0, 'm_majoron': 1., 'Gamma_eff_majoron': 10.}, ['majoron']),

    # Dark radiation and the dark matter it interacts with
    'WZDR': Model({'N_wzdr': 0.5, 'log10_zt_wzdr': 4.3}, ['wzdr']),
    'idr': Model({'N_idr': 0.34}, ['idm_dr_idr']),
    'idm_dr': Model({'f_idm_dr': 0.5, 'xi_idr': 0.3, 'a_idm_dr': 1e4, 'nindex_idm_dr': 4}, ['idm_dr_idr']),
    # The tolerance: with self-interacting neutrinos as well, the default leaves C_L^phiphi 3% apart between the gauges.
    'DRMD': Model({'f_idm_drmd': 0.1, 'delta_Neff_drmd': 0.5, 'z_stop': 1e4, 'G_over_aH_drmd_ini': 1e5,
                   'tol_perturb_integration': 1e-6}, ['idm_drmd_idr_drmd']),
    # A linear grid: with 20 logarithmic bins the gauges disagree, by the error of the integral of df/dln q.
    'dr_psd': Model({'drx.type': 'dr_psd', 'drx.statistics': 'fermion', 'drx.dr_f_ini_l': 0.1, 'drx.dr_N_q': 14,
                     'drx.dr_q_sampling': 'linear', 'drx.dr_q_max': 16, 'drx.l_max': 5}, ['dr_psd']),

    # Decays
    'dcdm': Model({'Omega_dcdmdr': 0.12, 'Gamma_dcdm': 100}, ['dcdm_dr']),
    'dcdm_wdm': Model({'omega_cdm': 0.06, 'w.type': 'dcdm_wdm', 'w.Omega_ini': 0.12, 'w.vkick': 0.01,
                       'w.Gamma': 20, 'w.momenta_bins': 8}, ['dcdm_wdm']),
    'dcdm_wdm_dr': Model({'omega_cdm': 0.06, 'w.type': 'dcdm_wdm_dr', 'w.Omega_ini': 0.12, 'w.epsilon': 0.1,
                          'w.Gamma': 20, 'w.momenta_bins': 8}, ['dcdm_wdm_dr']),
    'decaying_nu': Model({'N_ur': 2.0328, 'd.type': 'ncdm_decay_dr', 'd.m': 0.3, 'd.T': 0.71611, 'd.deg': 1,
                          'd.Gamma': 1e3, 'd.quadrature_strategy': 1, 'd.momenta_bins': 5, 'd.l_max': 8,
                          'd.l_max_dr': 8}, ['ncdm_decay_dr']),

    # Geometry and dark energy
    'open': Model({'Omega_k': 0.01}),
    'closed': Model({'Omega_k': -0.01}),
    'w0wa': Model({'Omega_Lambda': 0, 'w0_fld': -0.8, 'wa_fld': -0.6}, ['fluid']),
    'w_fluid': Model({'Omega_Lambda': 0, 'w0_fld': -0.9, 'cs2_fld': 0.5, 'use_ppf': 'no'}, ['fluid']),
    'PEDE': Model({'Omega_Lambda': 0, 'fluid_equation_of_state': 'PEDE'}, ['fluid']),
    'pheno_axion': Model({'fluid_equation_of_state': 'pheno_axion', 'n_pheno_axion': 3, 'log10_axion_ac': -3.5,
                          'fraction_fld_ac': 0.1, 'Theta_initial_fld': 2.8}, ['fluid']),
    'sign_switch': Model({'z_switch_lambda': 1.7}),
    'quintessence': Model({'Omega_scf': 0.1, 'attractor_ic_scf': 'yes', 'scf_parameters': '10, 0, 0, 0'},
                          ['scalar_field'], HMCODE_DARK_ENERGY),
    'axion_EDE': Model({'scf_potential': 'axion', 'n_axion': 3, 'Theta_initial_scf': 2.7, 'f_peak_scf': 0.1,
                        'log10_z_peak_scf': 3.5}, ['scalar_field']),
    'two_fields': Model({'a1.type': 'scalar_field', 'a1.Omega': 0.05, 'a1.potential': 'axion', 'a1.f': 0.5,
                         'a1.Theta_initial': 2.0, 'q.type': 'scalar_field', 'q.Omega': 0.02,
                         'q.parameters': '10, 0, 0, 0', 'q.attractor_ic': 'yes'}, ['scalar_field'], HMCODE_DARK_ENERGY),
    'NEDE': Model({'f_NEDE': 0.1, 'm_NEDE': 316.2278, 'Omega_trigger_NEDE': 0.004}, ['nede', 'ula']),
    'ultralight_axion': Model({'m_ula': 1e-27, 'Omega_ula': 0.02}, ['ula']),
    'type3': Model({'Omega_fld': 0, 'Omega_scf': 0.7, 'attractor_ic_scf': 'no', 'scf_parameters': '1, 1.22',
                    'scf_veta': -0.5}, ['cdm_scf_momentum'], HMCODE_DARK_ENERGY),
    'idm_ide': Model({'omega_idm_eff': 0.06, 'xi_ide': -0.1, 'omega_cdm': 0.06}, ['idm_ide'], HMCODE_DARK_ENERGY),

    # Modified gravity
    # From lambda_st = 1.0e-108 on the field's parametric resonance is refused (3.42e-108 at the H0 Olympics).
    'EMG': Model({'xi_st': 0.3, 'phi_ini_st': 0.49, 'lambda_st': 5e-109}, ['scalar_tensor'], NO_TENSORS),
    'Brans_Dicke': Model({'N_st': 0, 'xi_st': 0.005, 'phi_ini_st': 14.142}, ['scalar_tensor'],
                         {**NO_TENSORS, **HMCODE_DARK_ENERGY}),
    'thawing_gravity': Model({'lambda_tg': 1.4, 'xi_phi_ini2_tg': -0.04, 'phi_ini_tg': -0.2}, ['thawing_gravity'],
                             {**NO_TENSORS, **HMCODE_DARK_ENERGY}),

    # Recombination, reionisation and BBN
    'HyRec': Model({'recombination': 'HyRec'}),
    'varying_constants': Model({'varying_fundamental_constants': 'instantaneous', 'varying_me': 1.01,
                                'varying_alpha': 1.001, 'YHe': 'network'}),
    'baryon_clumping': Model({'baryon_clumping_b': 0.5}),
    'modified_recombination': Model({'modrec_Delta_z': 20, 'modrec_A_gauss': 0.2, 'modrec_z_gauss': 1000,
                                     'modrec_sigma_gauss': 150}),
    'annihilation': Model({'annihilation': 1e-7}),
    'reio_tanh': Model({'reio_parametrization': 'reio_half_tanh', 'tau_reio': 0.06}),
    'reio_bins': Model({'reio_parametrization': 'reio_bins_tanh', 'binned_reio_num': 3, 'binned_reio_z': '8,12,16',
                        'binned_reio_xe': '0.8,0.2,0.1', 'binned_reio_step_sharpness': 0.3}),
    'reio_many_tanh': Model({'reio_parametrization': 'reio_many_tanh', 'many_tanh_num': 2, 'many_tanh_z': '3.5,11.3',
                             'many_tanh_xe': '-2,-1', 'many_tanh_width': 0.5}),
    'reio_inter': Model({'reio_parametrization': 'reio_inter', 'reio_inter_num': 8,
                         'reio_inter_z': '0,3,4,8,9,10,11,12', 'reio_inter_xe': '-2,-2,-1,-1,0.9,0.5,0.1,0'}),
    'bbn_network': Model({'YHe': 'network'}),
    'bbn_neutrinos': Model({'YHe': 'network', 'bbn_neutrinos': 'density_matrix', 'bbn_density_matrix_momenta': 12,
                            'bbn_density_matrix_y_max': 20, 'bbn_reheating_temperature': 3}, ['bbn_neutrinos']),

    # Primordial spectra
    'isocurvature': Model({'ic': 'ad,nid,cdi', 'c_ad_cdi': -0.5}),
    'neutrino_isocurvature': Model({'ic': 'ad,nid'}),
    'inflation_V': Model({'P_k_ini type': 'inflation_V'}),
    'inflation_H': Model({'P_k_ini type': 'inflation_H'}),

    # How it is computed
    'theta_s': Model({'100*theta_s': 1.0411}),
    'TAM_hierarchy': Model({'hierarchy': 'tam'}),
    'ndf15': Model({'evolver_perturbations': 1}),
    'full_sky_lensing': Model({'accurate_lensing': 1}),
}

# Models that meet each other. The carousel draws such combinations at random.
COMBINATIONS = {
    'closed+Mnu+w0wa': ['closed', 'Mnu', 'w0wa'],
    'open+isocurvature': ['open', 'isocurvature'],
    'Mnu+axion_EDE': ['Mnu', 'axion_EDE'],
    'closed+dcdm+HyRec': ['closed', 'dcdm', 'HyRec'],
    'DRMD+self_interacting_nu': ['DRMD', 'self_interacting_nu'],
    'Mnu+idm_dr+sign_switch': ['Mnu', 'idm_dr', 'sign_switch'],
}

OUTPUTS = [
    {},
    {'output': 'mPk', 'P_k_max_1/Mpc': 2},
    {'output': 'tCl'},
    {'output': 'tCl pCl lCl'},
    {'output': 'mPk tCl lCl', 'P_k_max_1/Mpc': 2},
    {'output': 'nCl sCl'},
    {'output': 'tCl pCl lCl nCl sCl'},
]
HALOFIT = [{}, {'non linear': 'halofit'}]
NONLINEAR = HALOFIT + [{'non linear': 'hmcode'}]
LENSING = [{}, {'lensing': 'yes'}]
MODES = [{}, {'modes': 't'}, {'modes': 's, t'}]
TENSOR_METHODS = [{'tensor method': method} for method in ('exact', 'photons', 'massless')]

KEY_SETTINGS = {
    'lensed': {'output': 'tCl pCl lCl mPk', 'P_k_max_1/Mpc': 2, 'lensing': 'yes', 'non linear': 'halofit'},
    'tensors': {'output': 'tCl pCl', 'modes': 's, t'},
    'counts': {'output': 'mPk nCl sCl mTk vTk', 'P_k_max_1/Mpc': 2, 'non linear': 'hmcode'},
}


def merge(*dicts):
    """One input of several. None if they disagree about a parameter."""
    merged = {}
    for d in dicts:
        for key, value in d.items():
            if merged.setdefault(key, value) != value:
                return None
    return merged


def product(*factors):
    return [merge(*choice) for choice in itertools.product(*factors)]


def is_incompatible(scenario):
    """Whether CLASS must refuse this input: a setting that would be ignored, or that has nothing to act on."""
    output = scenario.get('output', '').split()
    modes = scenario.get('modes', 's')
    has_cmb = 'tCl' in output or 'pCl' in output
    if 't' in modes and not has_cmb:
        return True
    if 'lensing' in scenario and not ('lCl' in output and has_cmb):
        return True
    if 'tensor method' in scenario and 't' not in modes:
        return True
    if 'non linear' in scenario and not output:
        return True
    if 's' not in modes and ('lCl' in output or 'ic' in scenario):
        return True
    if 'ic' in scenario and not output:
        return True
    if 'inflation' in scenario.get('P_k_ini type', ''):
        return not ('s' in modes and 't' in modes) or 'i' in scenario.get('ic', '')
    return False


def covering(*factors):
    """A short list of settings in which every pair of choices from two factors that CLASS accepts occurs.

    Greedy: always the setting that adds the most new pairs."""
    def pairs(choice):
        return set(itertools.combinations(enumerate(choice), 2))

    settings = {}
    for choice in itertools.product(*(range(len(factor)) for factor in factors)):
        setting = merge(*(factor[i] for factor, i in zip(factors, choice)))
        if not is_incompatible(setting):
            settings[choice] = setting
    missing = set().union(*(pairs(choice) for choice in settings))
    chosen = []
    while missing:
        best = max(settings, key=lambda choice: len(pairs(choice) & missing))
        missing -= pairs(best)
        chosen.append(settings[best])
    return chosen


COVERING = covering(OUTPUTS, NONLINEAR, LENSING, MODES)


def describe(setting):
    """A short name of a setting, for the names of the tests."""
    words = [setting.get('output', 'background')]
    words += [str(setting[key]) for key in ('non linear', 'modes', 'tensor method') if key in setting]
    words += ['lensed'] if 'lensing' in setting else []
    return '_'.join(''.join(c if c.isalnum() else ' ' for c in ' '.join(words)).split())


def combine(names, setting):
    """The input of several models with a setting. None if a model refuses the setting, or if they
    disagree about a parameter."""
    models = [MODELS[name] for name in names]
    if not all(model.allows(setting) for model in models):
        return None
    return merge(*(model.parameters for model in models), setting)


def named(names, settings):
    """{name: input} of each model or combination in `names` with each setting that it allows."""
    result = {}
    for name in names:
        for setting in settings:
            scenario = combine(COMBINATIONS.get(name, [name]), setting)
            if scenario is not None:
                result[f'{name}_{describe(setting)}'] = scenario
    return result


def scenarios(level):
    """{name: input} of a TEST_LEVEL. Includes inputs that CLASS must refuse, see is_incompatible()."""
    grid = product(OUTPUTS, HALOFIT, LENSING)
    result = named(['LCDM'], grid)
    if level > 0:
        result.update(named(['Mnu_degenerate', 'Mnu'], grid))
    if level > 1:
        result.update(named(['LCDM'], product(OUTPUTS, HALOFIT, LENSING, MODES[1:])))
        result.update(named(['Mnu', 'closed'], product(OUTPUTS[2:4], MODES[1:], TENSOR_METHODS)))
        result.update(named([*MODELS, *COMBINATIONS], KEY_SETTINGS.values()))
    if level > 2:
        # A third of COVERING each: with all of it the nightly would take over an hour.
        result.update(named(['LCDM'], COVERING))
        for i, name in enumerate([*MODELS, *COMBINATIONS]):
            result.update(named([name], COVERING[i % 3::3]))
    return result


def memory_check_scenarios(level):
    """The inputs of the nightly Valgrind runs, {name: input}. A fault in memory shows whenever its line
    runs, so these are few.
    level 1, at the default precision: LambdaCDM and massive neutrinos with COVERING, every other one
    in Newtonian gauge.
    level 3: LambdaCDM with COVERING in both gauges; every model with the first of KEY_SETTINGS, and with
    the others in Newtonian gauge."""
    def newtonian(runs):
        return {name + '_N': merge(run, {'gauge': 'newtonian'}) for name, run in runs.items()}

    if level < 2:
        return {**named(['LCDM', 'Mnu'], COVERING[::2]), **newtonian(named(['LCDM', 'Mnu'], COVERING[1::2]))}
    names = [*MODELS, *COMBINATIONS]
    first, *others = KEY_SETTINGS.values()
    lcdm = named(['LCDM'], COVERING)
    runs = {**lcdm, **newtonian(lcdm), **named(names, [first]), **newtonian(named(names, others))}
    return {name: run for name, run in runs.items() if not is_incompatible(run)}


# In Newtonian gauge the CDM isocurvature mode is a small difference of large terms. The default tolerance
# is enough in LambdaCDM (1% in TT at l = 2), but leaves 20% where ndf15 integrates, and a factor of 100
# with quintessence. The synchronous gauge is within 0.4% of a tight tolerance in all of them. explanatory.ini
# has the settings that bring the two gauges together.
NOT_IN_CAROUSEL = ('LCDM', 'isocurvature')


def carousel(seed, number=50):
    """`number` random combinations of two or three models, each with a random setting of COVERING,
    {name: input}. The same seed gives the same ones, until MODELS changes. The carousel
    compares the gauges, and at the default tolerance ndf15 alone makes some differ by more than the
    test allows in Newtonian gauge: 8% in P(k) at k = 2/Mpc for self-interacting neutrinos beside
    quintessence. omega_b is drawn from inside the range the perturbations accept (with the default Omega_b, a
    large h from 100*theta_s leaves it). YHe is fixed unless a model sets it: random combinations leave
    the sBBN table in N_eff."""
    draw = random.Random(seed)
    models = [name for name in MODELS if name not in NOT_IN_CAROUSEL]
    result = {}
    while len(result) < number:
        names = draw.sample(models, draw.choice((2, 3)))
        setting = draw.choice(COVERING)
        scenario = combine(names, setting)
        if scenario is not None and not is_incompatible(scenario):
            result[f"{'+'.join(names)}_{describe(setting)}"] = {
                'tol_perturb_integration': 1e-5, 'YHe': 0.25, 'omega_b': round(draw.uniform(0.006, 0.038), 4),
                **scenario}
    return result
