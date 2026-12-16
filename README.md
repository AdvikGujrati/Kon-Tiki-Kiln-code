# ThermoHarvest — Kon-Tiki kiln thermal monitoring

**Advik Gujrati | Inventure Academy, Bangalore, India**

## Research overview

This study investigates whether biomass layer-addition decisions made by trained artisans during Kon-Tiki biochar production leave a reproducible thermal signature that can be detected using a simple causal rule. The aim is to establish a scientific basis for temperature-based process monitoring and future operator guidance.

A custom ESP32 logger recorded temperatures from three K-type thermocouples at approximately 1 Hz, alongside manually timestamped biomass additions. Nine field burns were conducted with three trained artisans at 2dot0 Farms. Burns 1–8 were observational; Burn 9 was a timing-perturbation experiment involving deliberately early additions.

## Key findings

- The eight observational burns contained 118 distinct additions after duplicate-marker handling.
- Additions occurred at a median of 82% of their thermal-cycle temperature range, compared with 54% under random timing.
- Leave-one-burn-out validation, with data-derived constants selected within training folds, achieved 91.5% recall, 71.1% precision and F1 = 0.80 when scoring the whole log.
- Approximately 87% of matched alerts followed the recorded additions; the median delay was 7–8 seconds. The rule therefore detects additions rather than demonstrating advance prediction.
- The thermal rule outperformed time-only methods that did not require recorded addition times, but its advantage over a timer restarted after each addition remained inconclusive.

## Repository structure

```text
Kon-Tiki-Kiln-code/
├── BioMassAdditionCode.ino
├── BioMassAdditionRule_Standalone.ino
├── README.md
├── requirements.txt
├── code/
│   ├── kontiki_core.py
│   ├── biochar_pipeline.py
│   ├── v13_validation.py
│   ├── v13_artisan.py
│   ├── v13_figures.py
│   ├── RULE_PSEUDOCODE.md
│   └── run_all.sh
└── data/
    ├── Burn_1.csv
    ├── ...
    └── Burn_9.csv
```

| File | Description |
| --- | --- |
| `BioMassAdditionCode.ino` | Archived field-logging firmware for three-probe temperature monitoring at 1 Hz, manual biomass-addition marking, local Wi-Fi dashboard and CSV logging |
| `BioMassAdditionRule_Standalone.ino` | ESP32 monitoring firmware, thermal rule, dashboard and CSV logging |
| `code/kontiki_core.py` | Shared loading, smoothing, rule, matching and scoring functions |
| `code/biochar_pipeline.py` | Development-set analysis, descriptive statistics and figures |
| `code/v13_validation.py` | Held-out validation, baseline comparisons, sensitivity and timing analyses |
| `code/v13_artisan.py` | Cross-artisan comparisons and leave-one-artisan-out validation |
| `code/v13_figures.py` | Revised validation and supplementary figures |
| `code/RULE_PSEUDOCODE.md` | Rule, scoring and validation procedure in pseudocode |
| `code/run_all.sh` | Runs the analysis scripts in dependency order |
| `data/` | Nine original field-burn temperature logs |

## Dataset

The CSV files contain the original logger records, including `Date`, `Time`, `Thermocouple_1_C`, `Thermocouple_2_C`, `Thermocouple_3_C` and `Event`. Temperatures are in degrees Celsius. `BIOMASS_ADDED` identifies manually recorded additions. The analysis groups records by elapsed second and merges addition markers less than five seconds apart; the original records are retained.

Artisan A operated Burns 1–3, Artisan B operated Burns 4–6, and Artisan C operated Burns 7–8. Burn 9 is analysed separately from the main observational dataset.

## Thermal rule

The rule uses TC1 (upper probe), applying a trailing three-sample median followed by a trailing three-sample mean. It tracks a running peak of the smoothed signal and calculates the reference-normalised decline:

```text
D = (peak - smoothed_temperature) / (peak - reference_temperature)
```

The development-set configuration uses a reference of 33.25 °C, a decline threshold of 0.15 and a refractory interval of 48 seconds. An alert resets the peak to the current smoothed value; peak tracking continues during the refractory interval. The denominator must be positive. The algorithm uses no future samples or manually recorded addition times as inputs.

For the primary held-out evaluation, data-derived constants are selected independently within each training fold. Alerts and additions are matched one-to-one within the applicable matching window. Recall, precision and F1 are calculated from those matches. All alerts in the full recorded log count in the primary evaluation, including cooling and quenching.

## Reproducing the analysis

Use Python 3 (the scripts require NumPy, pandas, Matplotlib, SciPy and scikit-learn). Clone or download the repository, then run the following from its root directory:

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
bash code/run_all.sh
```

Alternatively, run the scripts individually in this order:

```bash
python3 code/biochar_pipeline.py
python3 code/v13_validation.py
python3 code/v13_figures.py
python3 code/v13_artisan.py
```

Generated outputs include `results/results.json`, `results/peak_events.csv`, `results/v13_results.json`, validation tables in `results/tables/`, cross-artisan results in `results/artisan/` and plots in `figures/`. The development-set and held-out scores are separate evaluations and should not be treated as interchangeable. The scripts use fixed random seeds for their randomisation and bootstrap procedures.

## Hardware and firmware

The standalone Arduino sketch uses an ESP32, three MAX6675 interface modules and three K-type thermocouples. It hosts a local Wi-Fi dashboard for temperature readings, manual addition markers, rule alerts and CSV export without internet connectivity.

To inspect or compile the sketch in Arduino IDE, place it in a folder named `BioMassAdditionRule_Standalone`, install the ESP32 board package and the MAX6675 library, and select the appropriate ESP32 board (the documented build target was ESP32 Dev Module with core 2.0.17). Configure the access-point credentials before flashing. Save existing device logs before changing firmware.

## Experimental validation and scope

The ThermoHarvest temperature-monitoring system was field-tested across nine Kon-Tiki kiln burns with three trained artisans at 2dot0 Farms. The original logger recorded temperature measurements and biomass-addition markers. The resulting experimental datasets were used to derive and retrospectively validate the thermal event-detection algorithm, which was subsequently incorporated into the ESP32 firmware.

The reported algorithm performance is based on retrospective validation of recorded field data. Prospective live-burn validation of the latest alert-enabled firmware remains an area for further research. The embedded implementation and offline analysis differ in filter startup handling; exact numerical equivalence has not been established.

Further research is needed to establish advance operator guidance, optimal addition timing, generalisability across kiln configurations and operators, and the relationship between addition timing and biochar quality. The exploratory elemental analysis is not a certification of biochar quality.

## Acknowledgements

Field access and artisan expertise were provided by 2dot0 Farms. Research guidance was provided by Prof. Chinmoy Ranjan (Indian Institute of Science). AI-assisted coding and analysis support was used during project development; the experimental observations, data and research decisions remain the author's responsibility.
