"""The notebooks on the site: {section: [(slug, file in notebooks/, extra files)]}.

Each becomes the page <section>/<slug>.html. Extra files are copied next to the notebook (scripts it runs).
To publish another notebook: add a line here, and its slug to the section's index.md. The page of a new model also
goes into PAGES in python/test_notebooks.py.
Design: docs/superpowers/specs/2026-12-27-model-notebooks-design.md.
"""

CURATED = {
    "tutorials": [
        ("warmup", "warmup.ipynb", []),
        ("distances", "distances.ipynb", []),
        ("thermo", "thermo.ipynb", []),
        ("cltt_terms", "cltt_terms.ipynb", []),
        ("one_k", "one_k.ipynb", []),
        ("one_time", "one_time.ipynb", []),
        ("many_times", "many_times.ipynb", []),
        ("varying_neff", "varying_neff.ipynb", []),
        ("neutrinohierarchy", "neutrinohierarchy.ipynb", []),
        ("varying_pann", "varying_pann.ipynb", []),
        ("growth_with_w", "Growth_with_w.ipynb", []),
        ("cl_st", "cl_ST.ipynb", []),
    ],
    "models": [
        ("interacting_ncdm", "self_interacting_neutrinos.ipynb", []),
        ("majoron", "majoron.ipynb", []),
        ("decaying_neutrinos", "decaying_neutrinos.ipynb", []),
        ("thermal_axion", "thermal_axion.ipynb", []),
        ("greybody", "greybody.ipynb", []),
        ("self_interacting_dr", "self_interacting_dr.ipynb", []),
        ("idm_dr", "idm_dr.ipynb", []),
        ("wzdr", "wzdr.ipynb", []),
        ("hot_nede", "hot_nede.ipynb", []),
        ("dr_psd", "dr_psd.ipynb", []),
        ("varying_constants", "varying_constants.ipynb", []),
        ("baryon_clumping", "baryon_clumping.ipynb", []),
        ("modified_recombination", "modified_recombination.ipynb", []),
        ("reionization", "reionization.ipynb", []),
        ("nucleosynthesis", "nucleosynthesis.ipynb", []),
        ("curvature", "curvature.ipynb", []),
        ("isocurvature", "isocurvature.ipynb", []),
        ("inflation", "inflation.ipynb", []),
        ("axion_species", "early_dark_energy.ipynb", []),
        ("nede", "nede.ipynb", []),
        ("ultralight_axion", "ultralight_axion.ipynb", []),
        ("momentum_exchange", "momentum_exchange.ipynb", []),
        ("idm_ide", "idm_ide.ipynb", []),
        ("early_modified_gravity", "early_modified_gravity.ipynb", []),
        ("brans_dicke", "brans_dicke.ipynb", []),
        ("thawing_gravity", "thawing_gravity.ipynb", []),
        ("ppf_dark_energy", "w0wa.ipynb", []),
        ("pede", "pede.ipynb", []),
        ("sign_switch", "sign_switch.ipynb", []),
        ("quintessence", "quintessence.ipynb", []),
        ("dcdm", "dcdm.ipynb", []),
        ("dcdm_wdm", "dcdm_wdm.ipynb", []),
        ("dcdm_wdm_dr", "dcdm_wdm_dr.ipynb", []),
    ],
    "showcases": [
        ("acoustic_wave", "acoustic_wave.ipynb", []),
        ("first_minutes", "first_minutes.ipynb", []),
        ("inflaton_potential", "inflaton_potential.ipynb", []),
        ("hubble_tension", "hubble_tension.ipynb", []),
        ("combining_species", "combining_species.ipynb", []),
    ],
}
