# Co-Optimizing the Silicon Stack: code and notebooks

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25770031.svg)](https://doi.org/10.5281/zenodo.25770031)

Companion repository of the graduate textbook

> Ian O'Connor, *Co-Optimizing the Silicon Stack: Design Methods for Emerging Devices, Photonics and AI Hardware*, Springer (forthcoming).

It holds three things:

| Folder | What it is | Book |
|---|---|---|
| `appendixA/` | The reference model of the running example (an edge-AI accelerator tile on the vertical nanowire library of Chapter 6) and the scripts behind every number and figure of Appendix A | Appendix A |
| `appendixC/` | The scripts behind the numbers of Appendix C (optimization in engineering design) and of the design review after Chapter 14, and the script that draws Figures C.1 and R.1 | Appendix C, design review |
| `notebooks/` | One notebook per *AI in the loop* box: the prompt, a check against the chapter's worked example, and the failure case of the box reproduced with numbers | Chapters 4 to 14 |

## Run it

In the browser, with nothing to install: open a notebook below in Google Colab.

| Chapter | Notebook | Open |
|---|---|---|
| 4 | Codebooks for a language model | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ioconnor930/sdtco-book/blob/main/notebooks/ch04_codebooks.ipynb) |
| 5 | Which device pairs make a gate | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ioconnor930/sdtco-book/blob/main/notebooks/ch05_device_pairs.ipynb) |
| 6 | An area model for a library | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ioconnor930/sdtco-book/blob/main/notebooks/ch06_area_model.ipynb) |
| 7 | Two models of one film | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ioconnor930/sdtco-book/blob/main/notebooks/ch07_film_models.ipynb) |
| 8 | IR drop on a column | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ioconnor930/sdtco-book/blob/main/notebooks/ch08_ir_drop.ipynb) |
| 9 | From error rate to laser current | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ioconnor930/sdtco-book/blob/main/notebooks/ch09_link_budget.ipynb) |
| 10 | What a photonic convolution delivers | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ioconnor930/sdtco-book/blob/main/notebooks/ch10_photonic_conv.ipynb) |
| 11 | A ring from filter specifications | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ioconnor930/sdtco-book/blob/main/notebooks/ch11_ring_design.ipynb) |
| 12 | One die or four | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ioconnor930/sdtco-book/blob/main/notebooks/ch12_chiplets.ipynb) |
| 13 | Sizing a fault-injection campaign | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ioconnor930/sdtco-book/blob/main/notebooks/ch13_fault_campaign.ipynb) |
| 14 | Checking an efficiency claim | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ioconnor930/sdtco-book/blob/main/notebooks/ch14_efficiency_claim.ipynb) |

On your own machine (Python 3.9 or later):

```bash
git clone https://github.com/ioconnor930/sdtco-book.git
cd sdtco-book
python -m pip install -r requirements.txt
python tools/run_notebooks.py          # runs every notebook; each check is an assert
cd appendixA
python tile.py                         # the model at its nominal point
python a4_sens.py                      # Section A.4: elasticities, Monte Carlo, Sobol indices
python a5_opt.py                       # Section A.5: single-objective optimization
python a6_mo.py                        # Section A.6: Pareto front
python a7_sur.py                       # Section A.7: surrogates and Bayesian optimization
python a8_rob.py                       # Section A.8: robust design
python figs.py                         # the figures of Appendix A (run a4_sens.py first)
cd ../appendixC
python design_review.py                # Appendix C examples and the design review: mapping, costs, checks
python laboratory.py                   # the laboratory of Section C.9 (writes search_log.csv)
python figures_v13.py                  # Figures C.1 and R.1 (needs Matplotlib and Liberation Sans)
```

`figs.py` reads the Monte Carlo samples that `a4_sens.py` saves, so run it after that script. The notebooks need only NumPy and SciPy; the Appendix A scripts also use SALib, pymoo, cma, scikit-learn and Matplotlib. `design_review.py` and `laboratory.py` need only the Python standard library and the model `appendixA/tile.py`; they use invented teaching data for the design review, not results of the research projects.

## What the notebooks are, and are not

Each notebook takes one design task from the box of its chapter. It shows what a correct answer must contain and how to check it against a hand calculation; it is not the output of any particular assistant, and it does not need one. Where the source data are not public (the polarization loop of Chapter 7), the notebook says what it uses instead.

## Errors

If you find an error in the code, a notebook or the book, please open an issue. Corrections are listed in `ERRATA.md` and acknowledged in later printings.

## How to cite

Use the *Cite this repository* button on GitHub, or the archive DOI [10.5281/zenodo.25770031](https://doi.org/10.5281/zenodo.25770031), which always resolves to the latest release. Please cite the book as well.

## Licence

Code (the `.py` files and the code cells of the notebooks): MIT licence, see `LICENSE`.
Text and figures of the notebooks: Creative Commons Attribution 4.0 International, see `LICENSE-CC-BY-4.0.md`.
The book itself is not covered by either licence.
