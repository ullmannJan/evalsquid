# evalsquid

`evalsquid` is a Python library for evaluating SQUID measurements and related
simulation data. It provides loaders, analysis routines, and plotting helpers
for data produced by GoldExI and IcMate3, plus utilities for Khapaev-style
simulations, spatial-resolution analysis, physics calculations, and LaTeX
tables.

The project is an early-stage research package (version `0.0.1`). It does not
currently provide a command-line interface; use its Python modules from your
own scripts or notebooks.

## Contents

- [Requirements and installation](#requirements-and-installation)
- [Quick start](#quick-start)
- [What the package includes](#what-the-package-includes)
- [Working with data and units](#working-with-data-and-units)
- [Development](#development)
- [Known limitations](#known-limitations)
- [License](#license)

## Requirements and installation

- Python 3.11 or newer
- The dependencies declared in [`pyproject.toml`](pyproject.toml), including
  NumPy, SciPy, Matplotlib, pandas, VisPy, and PyQt5
- Shapely is needed by the Khapaev module. PyYAML is needed by
  `spatial_resolution`.

Clone or download this repository, then install it in editable mode:

```bash
python -m pip install -e .
```

For Khapaev and spatial-resolution functionality, install the additional
packages as well:

```bash
python -m pip install shapely pyyaml
```

The Khapaev module is imported when `evalsquid` is imported, so Shapely is
needed even when importing the package's top-level namespace.

## Quick start

### Load and plot a GoldExI Ic(H) measurement

GoldExI `.dat` files are read as tab-delimited text. `load_IcH` separates
alternating coil-current and critical-current columns into two arrays.

```python
from pathlib import Path

from evalsquid import goldexi

data_file = Path("data/measurement.dat")
i_coils, i_criticals = goldexi.load_IcH(data_file)

# Set show=True to display the plot. The returned object is a Matplotlib Axes.
ax = goldexi.plot_IcH(i_coils, i_criticals, show=True, close=False)
```

If the file contains a final row of zeros, pass `lastrow_zeros=True` to
`load_dat_file` or through `load_IcH`. `load_IcH` also accepts an
`interv_i_coil` range to select a section of a sweep.

### Calculate an effective area

`effective_area` converts a magnetic-field period into an effective area using
the flux quantum, `PHI_0`.

```python
from evalsquid.physics import effective_area

field_period_tesla = 50e-6
area_square_metres = effective_area(field_period_tesla)
print(f"Effective area: {area_square_metres:.3e} m^2")
```

### Load an IcMate3 critical-current matrix

IcMate3 matrix files are loaded as NumPy arrays. The default delimiter is a
semicolon; pass a different delimiter if your file uses another format.

```python
from pathlib import Path

from evalsquid import icmate3

ic_matrix = icmate3.load_IcMatrix(
    Path("data/IcMatrix.txt"),
    delimiter=";",
)
print(ic_matrix.shape)
```

See the module functions and their docstrings for options such as saving and
formatting matrices, extracting maxima, calculating or fitting current-phase
relations (CPRs), and plotting.

## What the package includes

### Measurement data

- **`evalsquid.goldexi`** — Load GoldExI `.dat` and V(phi) data; inspect and
  plot Ic(H), V(phi), and IV curves; extract critical-current maxima,
  modulation widths, effective areas, and related quantities.
- **`evalsquid.icmate3`** — Load, combine, format, and save Ic matrices;
  analyze modulation peaks and CPRs; fit CPR data; and work with exported
  V(phi) and IV data.

### Simulation and spatial analysis

- **`evalsquid.khapaev`** — Read Khapaev setup and output files, load and format
  magnetic-field data, create simulation input/configuration files, and build
  or plot geometry.
- **`evalsquid.khapaev.KhapaevGeometry`** — Store geometry points, arcs, and
  holes for Khapaev-style geometry output.
- **`evalsquid.spatial_resolution`** — Fit common point-spread functions,
  calculate amplitude modulation and resolution distances, and process
  spatial-resolution and magnetic-field simulation data.

These utilities operate on files created by the corresponding measurement or
simulation software; those external applications and their file formats are
not included in this repository.

### General utilities

- **`evalsquid.physics`** — Flux-quantum-based effective-area calculations,
  SQUID displacement estimates, voltage-offset analysis, and critical-current
  index detection.
- **`evalsquid.constants`** — Physical constants including `PHI_0`, `MU_0`,
  and `BOHR_MAGNETON`.
- **`evalsquid.plotting`** — Matplotlib helpers for plot layout, legends,
  formatting, and saving.
- **`evalsquid.plot_vispy`** — Interactive plotting using VisPy.
- **`evalsquid.strings`** — Helpers for formatting values and units, including
  LaTeX-oriented output.
- **`evalsquid.latex_table`** — Build LaTeX table fragments and rows from
  strings or arrays.
- **`evalsquid.maths`** — Small mathematical helpers, including a Gaussian
  function.
- **`evalsquid.utils`** — General utilities such as a console progress bar.

## Working with data and units

- Use `pathlib.Path` or strings for file paths; most file loaders accept
  either.
- File layouts and units vary by instrument and function. Read the relevant
  function's docstring before processing a dataset, especially before
  combining measurements or interpreting fitted values.
- For example, `goldexi.load_IcH` returns the values read from the data file,
  while `icmate3.load_V_phi` documents its returned arrays and applies scaling
  to the loaded current and voltage values.
- Many plotting functions accept scaling factors, axes, and save/show options.
  Their defaults are intended for common measurement units, but should be
  checked against the units in your input data.

## Development

Install the package and its declared dependencies in editable mode, then run
your scripts or notebooks from the repository environment:

```bash
python -m pip install -e .
python -c "import evalsquid"
```

If you work with Khapaev or spatial-resolution features, also install Shapely
and PyYAML as described above. No test or lint command is currently specified
in the project configuration.

## Known limitations

- `icmate3.generate_V_phi` is currently a stub and raises
  `NotImplementedError`.
- `KhapaevGeometry.addTerminal` is documented in the source as not fully
  implemented.
- Several workflows depend on the exact file formats and conventions of
  external measurement or simulation tools. Validate results against your
  instrument settings and known reference data.

## License

This project is distributed under the MIT License. See [`LICENSE`](LICENSE)
for the license text.
