# Photon-dose verification for photocatalysis

Habib Hamam · software and numerical replication · version 4.0.0

[Zenodo archive](https://doi.org/10.5281/zenodo.25776266) · [GitHub](https://github.com/hamamh66/photon-dose-verification)

The software identifies wavelength choices that survive every allowed calibration. It constructs a curve attaining each cost bound and checks it against a separate shortest-path computation. In the six-row peroxide example the nominal-band energy choice at 590 nm tolerates 3.67% independent product error under the chosen bounds. This is a model-dependent decision margin. No new laboratory data are claimed.

## Quick start

Open Photon_Calculator_v4.html in a modern browser. It runs offline. The seven examples reproduce the input rows. Edit the comma-separated records, choose independent uncertainty bounds and export the derived results. Keep the input records and uncertainty settings separately. The calculator covers the direct scale test, inverses, bounded coverage and pairwise yield order. The decision panel compares photon and nominal-band energy costs with a common slope cap. For electrical demand, use the efficiency example in the notebook.

In an empty working folder use Python 3.12 with NumPy 2.x and Matplotlib 3.9 or later. Run Photon_Audit_v4.ipynb from top to bottom using a Jupyter Python kernel. It includes all inputs, code and figures. Alternatively copy audit.py and figures.py to a new working folder and run

    python3 audit.py
    python3 figures.py

The scripts write the CSV and PDF outputs in the current folder and replace same-named outputs. Data are embedded in audit.py and the notebook. Editing inputs.csv alone will not change a rerun. Use the HTML worksheet for custom records. The six-row simulation is a specified model, not a generic significance test. Seed 260529. Numerical checks used Python 3.12, NumPy 2.5.5 and Matplotlib 3.11.2. Differences in last digits across environments are possible.

## Source ledger

- Meng et al. https://doi.org/10.1016/j.apcatb.2026.127921 — unnumbered table in supporting information §1.1, checked against the original DOCX, page S2. Six rows. The reported area notation is interpreted as 9.07 square centimetres. The published 5.5% is rounded. The count-derived percentages are recalculations. https://ars.els-cdn.com/content/image/1-s2.0-S0926337326015432-mmc1.docx
- T. Li et al. https://doi.org/10.1039/D0CE00738B — Table S2 and the five worked equations below it. Power is total mW. https://www.rsc.org/suppdata/d0/ce/d0ce00738b/d0ce00738b1.pdf
- D. Ma et al. https://doi.org/10.1039/D0TA03933K — p. S-2, 420 nm worked calculation. Power density times area, four hours. https://www.rsc.org/suppdata/d0/ta/d0ta03933k/d0ta03933k1.pdf
- J. Li et al. https://doi.org/10.1039/D5TA05338B — Table S3 and worked example. 25.4 mW is total power in the printed equation. A further area multiplier would double count geometry. Only one explicit photon count. https://www.rsc.org/suppdata/d5/ta/d5ta05338b/d5ta05338b1.pdf

- H. Zhou et al. https://doi.org/10.1039/D1NJ00608H — 380 and 420 nm worked AQE equations, pp. 7–8. https://www.rsc.org/suppdata/d1/nj/d1nj00608h/d1nj00608h1.pdf
- N. Arif et al. https://doi.org/10.1039/D1RA00781E — Table S1 with four worked calculations. https://www.rsc.org/suppdata/d1/ra/d1ra00781e/d1ra00781e1.pdf
- M. Xu et al. https://doi.org/10.1039/D2TC00500J — Table S3 with four worked calculations. Power is read from the substitutions in the equations. https://www.rsc.org/suppdata/d2/tc/d2tc00500j/d2tc00500j1.pdf

To check the primary rows, obtain the original Word supplement from its publisher and run python3 verify_source.py /path/to/1-s2.0-S0926337326015432-mmc1.docx. The verified file has SHA-256 78493c12c14b281d6cd266bec6238ef9f5b673d63faff5bc31bd6150fb6529e1. The program checks the six table rows, irradiances, time and printed area notation. Meng main-text rates and printed yields are from the discussion of Fig. 3c–d. Timing inferred from the rates assumes matching runs and a 0.1 mg loading. The 7200 s exposure remains the primary input.

Source papers and raw instrument records are not redistributed. These are numerical checks on published records. The studies were selected for explicit calculations and are not a representative sample.

## Output guide

- inputs.csv contains the 27 records. A blank area means the preceding column is total mW. Otherwise the column is mW/cm². Blank fields mean no value used. Product is in micromoles and yields are percentages.
- audit.csv gives optical power, reconstructed count D, ratio D/N, two recalculated percentages, required power and area, yield-implied count and ratio, and radiant energy per micromole. The yield-implied ratio depends on the product assay.
- intervals.csv gives lower and upper scale bounds for explicit counts. Relative bounds are 5% power, 5% area when applicable, 1% time, 0.5% count and an absolute 2 nm band allowance.
- rankings.csv checks all 15 carbon-dot pairs. drift.csv gives the minimum log-log slope bound for the two initial multi-band count series. Empty wavelength fields indicate zero required variation.
- simulation.csv gives controlled and full-pattern trials, Wilson bounds, residual factor quantiles and theoretical probabilities where evaluated. Seven scenarios share 100,000 random draws.
- choices.csv and pairs.csv report dimensionless regret factors and paired cost ratio ranges for five series with multiple explicit counts. Alpha 0 means photon cost and 1 means energy at the nominal wavelength. Each series is run at its minimum slope, 2, 4 and 100. The last cap is nonbinding for these examples. Ties are resolved by first occurrence.
- margin.csv gives the signed product tolerance at equal delivery efficiency. A negative value indicates an unresolved choice even at zero error. energy.csv instead uses power, area and time directly, with no wavelength or count errors. main_text.csv checks rate-to-amount matching and a one-hour sensitivity scenario.
- decision.pdf, dose.pdf, external.pdf, power.pdf and Graphical_Abstract.pdf are vector plots reproduced by figures.py.

A scale multiplies printed counts. A successful fit cannot establish absolute accuracy. A failed fit cannot distinguish geometry, a change in optical reference plane, transcription, and other causes. Before interpreting a yield, obtain incident spectral power and matching product records from the same run.

## Attribution

The software is released under the MIT License. Please cite Habib Hamam, Photon-dose verification and robust wavelength selection for photocatalysis, v4.0.0, Zenodo, https://doi.org/10.5281/zenodo.25776266 and the relevant source studies. Original publications retain their own terms. AI-assisted tools were used for implementation, numerical verification and documentation.
