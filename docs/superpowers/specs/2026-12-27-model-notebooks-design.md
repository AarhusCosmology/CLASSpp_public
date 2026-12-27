# A notebook for every model, and a few showcases

**Status (2026-12-27):** the first batch is built and reviewed (site changes, Wess-Zumino dark radiation, varying
constants, the acoustic wave); the other families follow as a stack of pull requests: dark radiation, neutrinos,
decaying dark matter, dark energy, early dark energy, the interacting dark sector, modified gravity,
recombination and BBN, geometry and initial conditions are built: all model pages. So are the five showcases. Tags: `[M]` measured, `[C]` the code says so, `[?]` open.

Extends the site of `2026-07-17-notebook-docs-site-design.md`; how notebooks are copied, executed and deployed stays as it is.

## Why

The reader is a first-year PhD student who is new to the code: knows LambdaCDM and some Python, but not the model, the
input parameters or the conventions of `classy`. After one notebook they can run the model with their own parameters,
say why the spectra change, and find the paper to read next.

Today the site has 12 tutorials and 5 model pages, while `python/scenarios.py` lists some 30 more physical models or
variants with working input `[C]`. Of the 5, two are validation reports of a pull request and one is mostly plots
without text.

## Goals

- One page for every physical model, all with the same outline.
- A new section, "Showcases", for things that are not one model.
- A species added later without a page is noticed by a test.

Not goals: a validation of the models (the tests and specs do that), fits to data, a reference for every parameter
(`explanatory.ini` is that), execution in the browser, new CLASS++ features.

It would be a failure if the pages read as one text with the names swapped, if a plot came without a reason for its
shape, or if a downloaded notebook did not run by itself.

## Approaches

1. **Handwritten, self-contained notebooks with a common outline. Chosen.** Each explains its own physics, and runs
   when downloaded alone. Costs some repeated plotting code and more text to review.
2. Generated from `scenarios.py` with one template. Always complete, but the same plots for every model, and no
   explanation of any.
3. One notebook per family. Easier to compare models, but longer pages and no page per model. The index is grouped by
   family instead, which keeps most of that.

A shared helper module was also dropped: the site's download link gives only the `.ipynb`, and a beginner should see
the `classy` calls.

## The outline of a model page

1. **The idea.** One paragraph, one or two equations, links to the key papers.
2. **Run it.** The smallest input that works, beside LambdaCDM.
3. **Parameters.** Name, meaning, sensible range, and the value that gives LambdaCDM back.
4. **Background or thermodynamics.** What the model does to rho(z), H(z) or x_e(z).
5. **CMB and P(k).** Ratios to LambdaCDM while one parameter varies, and why they look like that.
6. **Pitfalls.** What the code refuses, and what is easy to get wrong.
7. **Try it yourself.** Two or three small exercises, without solutions.

A section that has nothing to say for a model is left out.

Conventions:
- The same LambdaCDM parameters everywhere, close to Planck 2018, given with `100*theta_s` fixed. The CMB measures that
  angle, so what remains in the ratio is the effect data could see; at fixed h most ratios are only shifted peaks. All
  42 entries of `scenarios.MODELS` that were tried run this way `[M]`. Pages where fixed h teaches more (curvature) show both.
- Input in dot syntax where a species has it. Only `classy`, numpy, scipy and matplotlib.
- Every number in the text is computed in the notebook or cited.
- Text for the public: papers, no pull requests or private repositories.
- Committed without outputs. Seven of the present notebooks have them `[M]`; the rewritten ones lose theirs.
- At most about 10 runs of CLASS and 15 s on a laptop. One run of a model with lensed CMB and P(k) takes 0.1 to 1.7 s
  at 6 threads `[M]`.

## The pages

**R** = rewritten from an existing notebook, **T** = an existing tutorial, linked from the index and left as it is.

| Family | Pages |
|---|---|
| Neutrinos and thermal relics | massive neutrinos (T), self-interacting neutrinos (R), majoron, decaying neutrinos, thermal axion, greybody relic |
| Dark radiation | N_eff (T), self-interacting dark radiation, dark radiation scattering on dark matter, Wess-Zumino dark radiation, Hot NEDE / DRMD (R), dark radiation with any momentum distribution |
| Decaying dark matter | to dark radiation, to warm daughters (R), to warm and massless daughters |
| Dark energy | w0-wa and PPF (R), PEDE and GPEDE, sign-switching Lambda, quintessence |
| Early dark energy and axions | axion-like early dark energy (R), cold NEDE, ultralight axions |
| Interacting dark sector | momentum exchange (Type 3), dark matter feeding dark energy |
| Modified gravity | early modified gravity with Rock 'n' Roll, Brans-Dicke, thawing gravity |
| Recombination and BBN | varying constants, baryon clumping, modified recombination, dark matter annihilation (T), reionization, BBN network |
| Geometry and initial conditions | curvature, isocurvature, inflation |

That is 28 new pages and 5 rewritten ones. Showcases:

1. **An acoustic wave** from a point overdensity, in real space, from the transfer functions at many redshifts. They are
   available to z = 2500 at least, in 0.1 s `[M]`.
2. **Combining models**: several new species in one universe, with dot syntax.
3. **The Hubble tension**: H0 against the sound horizon at fixed theta_s, for the early- and late-time models. No fit.
4. **The first minutes**: the light elements from the BBN network.
5. **From an inflaton potential to the CMB.**

**Held back:** low-reheating cosmologies (`bbn_neutrinos`), and the inverse decays and the proxy of the decaying
neutrinos, until the papers that present them are public. The test below names what is held back, with the reason.

## In the repository

- The reports `dcdm-wdm-massive-decay-products.ipynb` (with its script) and `370-axion-species.ipynb` leave the site but
  stay in `notebooks/`.
- Notebooks in `notebooks/`, named after the page. The rewritten ones take such a name too; the URLs stay.
- The `CURATED` list moves from `conf.py` to `doc/site/curated.py`, so that a test can read it without running Sphinx.
  It gets the section `showcases`; so do the landing page and `.gitignore`.
- `doc/site/models/index.md` has one list per family, with a line on each model.
- `python/test_notebooks.py`, next to `test_scenarios.py` and without a build of CLASS: every entry of
  `scenarios.MODELS` has a page, or a reason why not (`ndf15` is not a model); every curated notebook exists, starts
  with a title and, if it is new or rewritten, has no outputs.

## Verification

- Each notebook is executed against a build of master, and its figures are looked at.
- Each model page is checked to give LambdaCDM back in the limit its table names.
- The site builds with `-W`, once without execution as in pull requests and once with it as in the nightly.
- The nightly docs job took 10 to 13 minutes in October `[M]`. The first three new pages
  take 4 to 5 s each on a laptop, and the whole site of 20 notebooks 150 s `[M]`, so 33 more should add well under 10 minutes `[?]`.

## Order

1. Wess-Zumino dark radiation, varying constants and the acoustic wave, with the site changes. **Stop for review**: they
   set the tone and level of the rest.
2. The other pages family by family, one pull request with one commit per family. They form a stack that is merged at
   once. The first raises the middle version number, each of the others the last one.
3. The other showcases. The test for missing pages comes last, when it can pass.
