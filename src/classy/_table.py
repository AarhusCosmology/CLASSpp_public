"""The tables classy returns."""


class Table(dict):
    """An output table of CLASS: its columns as numpy arrays, by name and in column order, as a
    dict, and its notes, the sentences CLASS writes above the columns in its output files, as the
    tuple `notes` (empty when the table has none).

    The getters built on CLASS's output tables return one: get_background(),
    get_thermodynamics(), get_bbn(), get_bbn_neutrinos(), get_bbn_neutrino_spectra(),
    get_primordial(), get_transfer() (one per initial condition when there are several) and
    get_perturbations() (one per k)."""

    notes = ()
