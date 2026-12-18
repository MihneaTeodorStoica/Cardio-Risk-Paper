# Dependencies and license notices

The [benchmark](../experiments/public_synthetic/README.md) and [paper build](../README.md#rebuild-the-paper) install dependencies from public package distributions. The lockfiles specify versions and hashes. This repository does not redistribute upstream calculator packages or coefficient tables. It does not include the calculator implementation, calibration data, or trained models from the earlier 32-calculator study. **Not for patient care or live clinical use.**

## PyCVDRisk

The three-calculator benchmark uses [`cvd-risk` 2.1.2](https://pypi.org/project/cvd-risk/2.1.2/) to calculate its reference scores. Its upstream [tag](https://github.com/m-aljasem/PyCVDRisk/tree/v2.1.2) resolves to `98024bea88a9bbc2898c8900f3082e1e47b3b293`. The downloaded wheel had SHA-256 `2af134bfa13c4e47e3c20e6ee2eeda0b66fea6c6cbe198e5118aeb2c3616d3eb`. The 107 package source files in the wheel matched the tagged files byte-for-byte before the benchmark ran.

The wheel includes MIT notices for PREVENT base and SMART2, and separate LGPL-3.0-or-later notices for QRISK2 and QRISK3. QRISK3 is a port of the ClinRisk code. These licenses do not establish clinical accuracy. The SMART2 port takes systolic blood pressure in mmHg and uses the effect per 10 mmHg. It is not the implementation used in the earlier 32-calculator study.

### QRISK3 ClinRisk disclaimer

The [upstream port](https://github.com/m-aljasem/PyCVDRisk/blob/98024bea88a9bbc2898c8900f3082e1e47b3b293/src/cvd_risk/qrisk3/qrisk3.py#L3-L15) attributes the C implementation to ClinRisk Ltd., copyright 2017, and supplies this notice alongside the score:

> The initial version of this file, to be found at http://svn.clinrisk.co.uk/opensource/qrisk2, faithfully implements QRISK3-2017. ClinRisk Ltd. have released this code under the GNU Lesser General Public License to enable others to implement the algorithm faithfully. However, the nature of the GNU Lesser General Public License is such that we cannot prevent, for example, someone accidentally altering the coefficients, getting the inputs wrong, or just poor programming. ClinRisk Ltd. stress, therefore, that it is the responsibility of the end user to check that the source that they receive produces the same results as the original code found at https://qrisk.org. Inaccurate implementations of risk scores can lead to wrong patients being given the wrong treatment.

## Other package notices

The benchmark uses NumPy and SciPy (BSD plus bundled notices), scikit-learn, cloudpickle, joblib, and threadpoolctl (BSD-3-Clause), and narwhals (MIT). See the license files in their distributions for bundled works. The paper build uses Pandoc through pypandoc-binary, Typst, Matplotlib, and their dependencies. This repository does not redistribute their wheels, and its MIT license does not apply to those packages. The Typst build uses DejaVu Serif. Rendered files may embed font subsets under the respective font licenses. The preprint uses the BioMed Central citation style; the journal manuscript uses [NLM/Vancouver with brackets, year-only dates and no issue numbers](https://www.zotero.org/styles/nlm-citation-sequence-brackets-year-only-no-issue). Both citation styles are separately attributed and licensed CC BY-SA 3.0. The official Applied Medical Informatics Word template is downloaded separately from the journal.
