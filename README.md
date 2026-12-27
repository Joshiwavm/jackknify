jackknify
=========
[![Documentation](https://img.shields.io/badge/docs-joshiwavm.github.io%2Fjackknify-2ea44f)](https://joshiwavm.github.io/jackknify/)
[![PyPI](https://img.shields.io/pypi/v/jackknify)](https://pypi.org/project/jackknify/)
[![DOI](https://zenodo.org/badge/593247898.svg)](https://zenodo.org/doi/10.5281/zenodo.12516584)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

``jackknify`` is a Python package that jackknifes ALMA visibilities to create noise realizations from the observations.

**Documentation and tutorials: [joshiwavm.github.io/jackknify](https://joshiwavm.github.io/jackknify/)**

- [How to jackknife Measurement Sets](https://joshiwavm.github.io/jackknify/notebooks/HowToJackknife.html)
- [How to use jackknify for line finding](https://joshiwavm.github.io/jackknify/notebooks/HowToLineFind.html)
- [How to visualize jackknifed Measurement Sets](https://joshiwavm.github.io/jackknify/notebooks/HowToVisualize.html)
- [Installation help](https://joshiwavm.github.io/jackknify/install.html)

The notebooks behind these tutorials are in [docs/notebooks](https://github.com/Joshiwavm/jackknify/tree/main/docs/notebooks).

Methodology
==========

Jackknifing is a simple but effective tool to characterize the underlying noise distribution of any type of data set. This tool specifically is implemented for interferometric data. ``jackknify`` splits half the visibilities randomly in two subsets, then multiplies one half with -1 so that when the data is binned, any signal present in the data is averaged out. All channels of one baseline at one time stamp get the same sign, so noise that is correlated between channels (e.g. after continuum subtraction) keeps its correlation. Set ``flip_per_channel=True`` to flip every channel independently, as in versions up to 0.3.0. This creates observation-specific noise realization of the data, which can be used to for instance, sample the likelihood a false detection. 

The full methodology can be found [here](https://ui.adsabs.harvard.edu/abs/2025A%26A...695A.204V/abstract) and is also used in [this work](https://arxiv.org/abs/2210.03754). 

Installation
============

``jackknify`` itself can be installed through

    pip install jackknify
    
To also use the fast JAX imaging (``Jack.gofast``), install the optional dependencies with

    pip install "jackknify[jax]"

or alternatively

    python -m pip install git+https://github.com/Joshiwavm/jackknify

or from the source

    git clone https://github.com/Joshiwavm/jackknify
    cd jackknify
    pip install -e .


## Command line

For the Glass-z13 Measurement Set in the [jackknife tutorial](https://joshiwavm.github.io/jackknify/notebooks/HowToJackknife.html), run

```sh
jackknify --msname data/Glass-z13.ms --data-col DATA \
    --field 3 --spws 0 --band Band7 --array C7 \
    --iters 3 --seed 42 --outdir noise
```

This produces three Measurement Sets in `noise/ms_files/` and their FITS cubes in
`noise/cubes/`, using seeds 42, 43 and 44. Choose a new output directory outside
the input Measurement Set. Each iteration copies the input, so allow disk space
for all the copies and images.

Use the field ID, spectral windows, band and array configuration of your observation.
For multiple windows, pass e.g. `--spws 0 1`. Each selected window must have a
single data description ID and a pair of parallel hands (XX/YY or RR/LL).
The CLI looks up these IDs from
the Measurement Set. The input column can be `DATA` (default) or
`CORRECTED_DATA`. The jackknifed visibilities go into the `DATA` column of each
copy, which is also used for imaging. Run `jackknify --help` for all options.

## Dependencies

``jackknify`` uses ``casatask`` and ``casatools`` to interface with CASA measurements. ``casatask`` and ``casatools`` requires ``casadata`` to load. Sadly, this is a  ~350 MB sized file making the installment a bit slow. Further, when performing line searches, we make use of the package ``interferopy``, which is a Python-based package for common tasks used in the observational radio/mm interferometry data analysis.

## Trouble shooting casatask installation (if needed) 

If you want to run `jackknify` on a Mac with an Apple Silicon chip, run it in a Rosetta terminal. To open a Rosetta session in your terminal, run:
    
    /usr/bin/arch -x86_64 /bin/zsh --login

Further, `casadata` will download and store examples sets into the folder:  ~/.casa/data. However, it might not have permission from the local machine to do so. If such an error comes up. Just run:

    mkdir ~/.casa/data

To make the folder. That should solve most problems. 
