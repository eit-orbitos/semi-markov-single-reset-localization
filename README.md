# Locating a single reset from two first-passage experiments

Toni Mladenovski and Mihail Mladenski. Open SemiMarkov_Reset_Localization_EN.pdf for the manuscript. The editable Word source contains four native equations and both figures.

The study uses synthetic inputs. The two-level contrast assumes an invariant routing matrix. The six-leaf example has four optimal designs among 64 tested subsets.

## Reproduction

Run the following commands in the extracted directory, using standard Python with assertions enabled. The verified environment used Python 3.12.16, SciPy 1.17.0 and Matplotlib 3.10.8. The linear programs use HiGHS through SciPy.

    sha256sum -c SHA256SUMS.txt
    python -m pip install -r requirements.txt
    python verify.py
    python verify_extensions.py

The primary tables are tests.csv, designs.csv and calibration_curve.csv. The summary and the exact remote-source, null, background and sampling checks are recorded in summary.json and extension_checks.json. The two PNG files are the figure originals.

## Citation and reuse

CITATION.cff gives the preferred citation. LICENSES.md specifies the terms for the manuscript, records and software.
