"""Every model has a page on the site, and every page a notebook. Needs no build of CLASS and no Sphinx."""
import json
import pathlib
import re
import sys

import pytest

from scenarios import MODELS

ROOT = pathlib.Path(__file__).resolve().parent.parent
SITE = ROOT / 'doc' / 'site'
sys.path.insert(0, str(SITE))
from curated import CURATED  # noqa: E402

# The page of each model in scenarios.py. A new model needs an entry here or in NO_PAGE.
PAGES = {
    'LCDM': 'tutorials/warmup',
    'Mnu_degenerate': 'tutorials/neutrinohierarchy',
    'Mnu': 'tutorials/neutrinohierarchy',
    'greybody': 'models/greybody',
    'thermal_axion': 'models/thermal_axion',
    'self_interacting_nu': 'models/interacting_ncdm',
    'majoron': 'models/majoron',
    'WZDR': 'models/wzdr',
    'idr': 'models/self_interacting_dr',
    'idm_dr': 'models/idm_dr',
    'DRMD': 'models/hot_nede',
    'dr_psd': 'models/dr_psd',
    'dcdm': 'models/dcdm',
    'dcdm_wdm': 'models/dcdm_wdm',
    'dcdm_wdm_dr': 'models/dcdm_wdm_dr',
    'decaying_nu': 'models/decaying_neutrinos',
    'open': 'models/curvature',
    'closed': 'models/curvature',
    'w0wa': 'models/ppf_dark_energy',
    'w_fluid': 'models/ppf_dark_energy',
    'PEDE': 'models/pede',
    'pheno_axion': 'models/axion_species',
    'sign_switch': 'models/sign_switch',
    'quintessence': 'models/quintessence',
    'axion_EDE': 'models/axion_species',
    'two_fields': 'showcases/combining_species',
    'NEDE': 'models/nede',
    'ultralight_axion': 'models/ultralight_axion',
    'type3': 'models/momentum_exchange',
    'idm_ide': 'models/idm_ide',
    'EMG': 'models/early_modified_gravity',
    'Brans_Dicke': 'models/brans_dicke',
    'thawing_gravity': 'models/thawing_gravity',
    'varying_constants': 'models/varying_constants',
    'baryon_clumping': 'models/baryon_clumping',
    'modified_recombination': 'models/modified_recombination',
    'annihilation': 'tutorials/varying_pann',
    'reio_tanh': 'models/reionization',
    'reio_bins': 'models/reionization',
    'reio_many_tanh': 'models/reionization',
    'reio_inter': 'models/reionization',
    'bbn_network': 'models/nucleosynthesis',
    'isocurvature': 'models/isocurvature',
    'neutrino_isocurvature': 'models/isocurvature',
    'inflation_V': 'models/inflation',
    'inflation_H': 'models/inflation',
}
NO_PAGE = {
    'bbn_neutrinos': 'held back until the paper on low reheating temperatures is public',
    'HyRec': 'how recombination is computed, not a model',
    'theta_s': 'an input parameter: every page uses it',
    'TAM_hierarchy': 'how the perturbations are computed, not a model',
    'ndf15': 'how the perturbations are computed, not a model',
    'full_sky_lensing': 'how lensing is computed, not a model',
}

NOTEBOOKS = {f'{section}/{slug}': ROOT / 'notebooks' / name
             for section, entries in CURATED.items() for slug, name, _ in entries}


def test_every_model_has_a_page_or_a_reason():
    assert not PAGES.keys() & NO_PAGE.keys()
    assert PAGES.keys() | NO_PAGE.keys() == MODELS.keys()
    assert set(PAGES.values()) <= NOTEBOOKS.keys()


@pytest.mark.parametrize('section', CURATED)
def test_index_lists_every_page(section):
    """In the table of contents and, if that is hidden, with a line that says what it is."""
    text, contents = (SITE / section / 'index.md').read_text().split('```{toctree}')
    slugs = [slug for slug, _, _ in CURATED[section]]
    assert sorted(slugs) == sorted(re.findall(r'^(\w+)$', contents, re.MULTILINE))
    if ':hidden:' in contents:
        assert all(f']({slug})' in text for slug in slugs)


@pytest.mark.parametrize('page', NOTEBOOKS)
def test_notebook_starts_with_a_title(page):
    cells = json.loads(NOTEBOOKS[page].read_text())['cells']
    assert cells[0]['cell_type'] == 'markdown'
    assert ''.join(cells[0]['source']).startswith('# ')


@pytest.mark.parametrize('page', [page for page in NOTEBOOKS if not page.startswith('tutorials/')])
def test_notebook_is_committed_without_outputs(page):
    """The nightly build runs them; outputs in git are large, and get old without anybody noticing."""
    for cell in json.loads(NOTEBOOKS[page].read_text())['cells']:
        if cell['cell_type'] == 'code':
            assert not cell['outputs'] and cell['execution_count'] is None
