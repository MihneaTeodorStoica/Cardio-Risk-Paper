# External dependencies and notices

**Not for patient care or live clinical use.** Install dependencies from their original distributions using the hash locks. This repo does not redistribute an external wheel, coefficients, vectorized calculator code, private teacher, calibration data or fitted weights.

## PyCVDRisk

[`cvd-risk` 2.1.2](https://pypi.org/project/cvd-risk/2.1.2/) is the external reference for the three-task post-study benchmark. Its upstream [tag](https://github.com/m-aljasem/PyCVDRisk/tree/v2.1.2) resolves to `98024bea88a9bbc2898c8900f3082e1e47b3b293`. The downloaded PyPI wheel was SHA-256 `2af134bfa13c4e47e3c20e6ee2eeda0b66fea6c6cbe198e5118aeb2c3616d3eb`; all 107 installed-package source archive members matched the tagged files byte-for-byte, before import or scoring. The wheel ships the original MIT notice and separate QRISK2/QRISK3 LGPL-3.0-or-later notices. PREVENT base and SMART2 use the package's MIT-licensed implementations; QRISK3 is an LGPL-3.0-or-later port of the ClinRisk code. None of these licenses is a statement of clinical accuracy. The SMART2 port scales SBP per 10 mmHg and is not the frozen historical teacher.

### QRISK3 ClinRisk disclaimer

The [upstream port](https://github.com/m-aljasem/PyCVDRisk/blob/98024bea88a9bbc2898c8900f3082e1e47b3b293/src/cvd_risk/qrisk3/qrisk3.py#L3-L15) attributes the C implementation to ClinRisk Ltd., copyright 2017, and supplies this notice alongside the score:

> The initial version of this file, to be found at http://svn.clinrisk.co.uk/opensource/qrisk2, faithfully implements QRISK3-2017. ClinRisk Ltd. have released this code under the GNU Lesser General Public License to enable others to implement the algorithm faithfully. However, the nature of the GNU Lesser General Public License is such that we cannot prevent, for example, someone accidentally altering the coefficients, getting the inputs wrong, or just poor programming. ClinRisk Ltd. stress, therefore, that it is the responsibility of the end user to check that the source that they receive produces the same results as the original code found at https://qrisk.org. Inaccurate implementations of risk scores can lead to wrong patients being given the wrong treatment.

## Other package notices

The scientific runtime lock uses NumPy and SciPy (BSD plus bundled notices), scikit-learn, cloudpickle, joblib and threadpoolctl (BSD-3-Clause), and narwhals (MIT). Read their license files in the distributions for bundled works. The separate paper lock uses Pandoc through pypandoc-binary, Typst, Matplotlib and dependencies. The release does not redistribute their wheels or claim their work under the companion's renderer license. Use DejaVu Serif for the Typst build; renderer outputs may embed font subsets under the respective font licenses.
