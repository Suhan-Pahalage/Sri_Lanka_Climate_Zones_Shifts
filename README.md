# Spatio-Temporal Shifts of Climate Zones in Sri Lanka and ML 2050 Projections

A Historical Trend Analysis of Spatio-Temporal Shifts in Sri Lanka's Official Climatic Zones and a Machine Learning Framework for 2050 Projections
> B.Sc. (Honours) in Applied Sciences(Undergraduate Final Year Research Project) - Department of Statistics, University of Sri Jayewardenepura, Sri Lanka Carried out in collaboration with the Department of Meteorology, Sri Lanka

---

## Overview

Global climate change is altering traditional rainfall distribution and agro-ecological boundaries across Sri Lanka. This study investigates historical spatio-temporal shifts in Sri Lanka's official climate zones and forecasts future boundary changes toward 2050. This project has three main goals:

1. **Estimate** rainfall distribution at non-gauge locations and impute missing historical data across Sri Lanka.
2. **Evaluate** boundary shifts in official Wet, Dry, and Intermediate zones using four distinct spatial and statistical methods.
3. **Predict** future spatial distributions of climate zones through 2050 using Random Forest and Convolutional Long Short-Term Memory (ConvLSTM) models.

---

## Data

* **Gauge Station Data:** 1931–2025 (Long-term historical observational records)
* **Interpolated Datasets:** 
  * Annual spatial data (1961–2020)
  * Monthly spatial data (2021–2025)
* **Variables:** Rainfall measurements (mm), spatial coordinates (latitude/longitude), zone classifications (Wet, Dry, Intermediate), and pixel boundary indicators.

---

## Methodology

### Spatial Imputation & Estimation
Implemented spatial interpolation methods to estimate rainfall at non-gauge locations and handle missing dataset values, ensuring continuous spatial coverage for boundary analysis.

### Boundary Shift Analysis (4 Methods)
| Method | Approach |
| :--- | :--- |
| **30-Year Moving Average** | Evaluates spatial rainfall distribution based on official rainfall thresholds over 30-year climate windows. |
| **Pixel Change Analysis** | Tracks annual pixel transitions between official climate boundaries and rainfall-derived boundaries per zone. |
| **Envelope Test** | Assesses whether observed boundary shifts are statistically significant across official climate zones. |
| **Unsupervised K-Means** | Clusters continuous rainfall values into 3 distinct zones to evaluate natural spatial shifts against official maps. |

### Machine Learning Forecasting
* **Random Forest Classifier:** Feature-based ensemble learning model for baseline spatial classification.
* **ConvLSTM (CNN-LSTM):** Spatio-temporal deep learning architecture designed to capture joint spatial features and temporal climate trends.

---

## Results

### Model Comparison
| Model | Architecture | Spatial Accuracy (%) |
| :--- | :--- | :---: |
| **ConvLSTM (CNN-LSTM)** | Deep Spatio-Temporal Network | **97.50%** |
| **Random Forest** | Ensemble Tree-Based Classifier | **79.23%** |

### Key Findings

* **Historical Boundary Shifts (1931–2025):**
  * All four analytical methods confirm that the **Wet Zone has shrunk**.
  * The **Dry Zone has expanded** into traditional Intermediate Zone areas.
  * In specific localized regions, the **Intermediate Zone has expanded** into the Dry Zone.
* **Future Projections (2050):**
  * **ConvLSTM** and **Random Forest** models project continued dynamic boundary changes between the Intermediate and Dry zones.
  * The **Wet Zone shows a slight expansion** back into the Intermediate Zone under future projections.
* **Conclusion:** Current official climate zone boundaries no longer reflect observed spatial rainfall distributions in several regions across Sri Lanka.

---

## Tech Stack

* **Languages:** Python / R
* **Data Processing & GIS:** `pandas`, `numpy`, `geopandas`, `rasterio`, `sf`, `raster`
* **Statistical Modeling & Clustering:** `scikit-learn` (K-Means), `statsmodels`
* **Machine Learning & Deep Learning:** `scikit-learn` (Random Forest), `PyTorch` / `TensorFlow` (ConvLSTM)
* **Visualization:** `matplotlib`, `seaborn`, `ggplot2`, `QGIS`

---

## Recommendations

1. **Update Official Climate Maps:** Policy planners and agricultural authorities should revise static official climate zone maps to reflect ongoing spatial shifts.
2. **Adapt Agricultural Strategies:** Crop planning and water management strategies should adapt to expanding Dry Zone boundaries in transitional areas.
3. **Deploy Spatio-Temporal Deep Learning:** Utilize ConvLSTM architectures for future spatial climate modeling due to its high spatial accuracy ($97.50\%$).
4. **District-Level Policy:** Apply local-level adaptive measures in regions where the Intermediate Zone is actively encroaching into Dry Zone boundaries.

---

## Author & Acknowledgements

* **Author:** Suhan Pahalage, Undergraduate Student, B.Sc. (Honours) in Applied Sciences (Statistics), Department of Statistics, University of Sri Jayewardenepura, Sri Lanka.
* Supervised by Dr.Thiyanga S. Talagala (University of Sri Jayewardenepura) and Mrs.Gayana K. Hendawitharana (Department of Meteorology)
* **Acknowledgements:** This research was carried out in collaboration with the Department of Meteorology, Sri Lanka, which provided the dataset used in this study.
