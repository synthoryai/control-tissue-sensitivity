# How the choice of control tissue changes an RNA comparison

Changing the reference tissue changed the estimated disease contrast. When we subtract the two additive contrasts, the shared case mean cancels. The remaining difference compares the reference groups.

[Interactive article](https://synthoryai.github.io/control-tissue-sensitivity/) · [Methods and decisions](METHODS.md) · [Full verification runs](https://github.com/synthoryai/control-tissue-sensitivity/actions/workflows/verify.yml) · [CSV](docs/estimates.csv) · [JSON](docs/evidence.json)

## Study

Canada compared the same 19 nonalcoholic steatohepatitis (NASH) cases with 20 simple-steatosis and 24 disease-free donors. In Denmark, 18 donors provided lesional and nonlesional arm biopsies and 21 donors provided healthy arm skin. We averaged repeat biopsies per donor and tissue.

With the 19 liver cases held fixed, 13 of 36 genes met the original change rule when the reference shifted between 24 disease-free donors and 20 with simple steatosis. In the Danish arm-skin analysis of 18 paired donors and 21 healthy controls, only two of 19 genes cleared the increase margin and one supported similarity. Thirteen were unresolved and three unmeasurable.

Age, BMI, recruitment and batch may differ between reference groups. Liver used a point estimate reaching or beyond ±0.35 with a 90% interval excluding zero. Skin required the oriented 90% interval beyond ±0.50. Comparing success rates would be misleading.

## Reproduce

**Processed-data reproduction** · 36 liver genes · 19 skin genes

The run rebuilds tissue contrasts from deposited measurements. Stored forecasts allow rescoring only. The Canadian liver measurements are on a log-like deposited scale whose exact transformation is uncertain. The two tissues have different decision rules.

The starting inputs are GSE89632 and GSE193309 expression data with frozen gene panels and forecasts. [Manifest](inputs.json) · [Reference answers](expected.json) · [Study implementation](study.py)

Use 64-bit CPython 3.13.5. The example below uses Windows PowerShell.

```powershell
git clone https://github.com/synthoryai/control-tissue-sensitivity.git
cd control-tissue-sensitivity
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --only-binary=:all: -r requirements.txt
.\.venv\Scripts\python.exe reproduce.py
```

On Linux or macOS, use the same clone and directory, followed by

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install --only-binary=:all: -r requirements.txt
.venv/bin/python reproduce.py
```

In an activated 3.13 environment the full command is `python reproduce.py`. Input transfer is 79.2 MB from public sources, plus the Python environment. Allow up to 2 GB of working disk space and 4 GB of available RAM as planning estimates. Runtime depends on download speed. Allow several minutes. No token or model API is required.

The command checks the inputs and calculates new results before reading out agreement. It compares keys, order, counts, categories and decisions exactly and uses absolute tolerance 1e-10 and relative tolerance 0 for floating-point estimates. It exits with a failure on drift. Field counts include metadata. They do not measure confidence in a biological conclusion.

Open `work/report/index.html` for your calculation and its CSV, JSON and verification receipt. Prior successful outputs are moved out of the current report on rerun. Downloaded files in `work/cache` are checked again before use. To run from empty storage use a new clone. The [published figure](https://synthoryai.github.io/control-tissue-sensitivity/) reads only the reviewed reference data at build time.

## Test and inspect

Run `python -m unittest -v` for offline regression tests and `python build_page.py` to rebuild the published page. Check `git diff --exit-code -- docs`. GitHub Actions performs the full calculation on a fresh runner and stores only aggregate outputs. Open a successful run to download its reproduction artifact and see the exact source revision.

## Interpretation

Only seven liver intervals were wholly beyond ±0.35. ACACA cleared the point threshold by 0.00000845 units. In skin, BTC became unresolved when regions were pooled. Neither forecasting exercise established a Synthory advantage. Among 25 resolved liver outcomes, a simple checklist got four right and Synthory two, with 16 and 22 abstentions respectively. Both got two of three resolved arm-skin labels right and abstained on the third.

Use matched reference populations and specify a margin and precision goal for each tissue before comparing results.

Synthory conducted a secondary analysis with internal AI review. The numerical check does not validate the upstream research process or establish a clinical decision rule. Original investigators and data providers retain credit for the studies linked below. Follow each provider’s terms for access and reuse.

- [Canadian liver study · histology and donor recruitment](https://doi.org/10.1002/hep.27695)
- [GSE89632 · Canada · liver expression and histology groups](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE89632)
- [Danish atopic dermatitis cohort · regional skin biopsies](https://doi.org/10.1016/j.jid.2022.10.004)
- [GSE193309 · Denmark · anatomical site and biopsy metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193309)
- [Ewald et al. · atopic dermatitis signature, Table 2](https://doi.org/10.1186/s12920-015-0133-x)
